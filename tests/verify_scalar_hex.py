"""Independent Q2/Q3 Hex qualification and repeated end-to-end measurements.

The reference uses GL5 tensor integration, an independently generated logical
mesh and partial-pivoted dense elimination. It does not call a production basis,
mapping, quadrature, partition reader, preconditioner or matrix assembly.
Only small reference cases form dense matrices; convergence checks integrate
the actual physical Qp samples. Timings and RSS are observations, not speed gates.
"""
from __future__ import annotations

import argparse
from collections import Counter, defaultdict
import csv
from functools import lru_cache
import hashlib
import itertools
import json
import math
from pathlib import Path
import re
import subprocess
import tempfile
import traceback
import xml.etree.ElementTree as ET

ROOT = Path(__file__).resolve().parents[1]
G5 = tuple(((1+x)/2, w/2) for x, w in ((-.9061798459386640, .2369268850561891),
    (-.5384693101056831, .4786286704993665), (0., .5688888888888889),
    (.5384693101056831, .4786286704993665), (.9061798459386640, .2369268850561891)))
CORNERS = ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))
FACES = ((0,3,2,1),(4,5,6,7),(0,1,5,4),(1,2,6,5),(2,3,7,6),(3,0,4,7))
NAMES = ('x_min','x_max','y_min','y_max','z_min','z_max')
CELL_BASE = 9_007_199_254_750_993
TOLERANCE = 2e-9


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def polynomial(a, x):
    r,s,t=x
    return sum(v*q for v,q in zip(a,(1,r,s,t,r*r,r*s,r*t,s*s,s*t,t*t)))


def exact(kind, x):
    value=1+sum((d+1)*x[d] for d in range(3)); gradient=[1.,2.,3.]; laplacian=0.
    if kind in ('quadratic','cubic'):
        p=2 if kind=='quadratic' else 3
        for d in range(3):
            value+=x[d]**p; gradient[d]+=p*x[d]**(p-1); laplacian+=p*(p-1)*x[d]**(p-2)
    elif kind=='sine':
        s=[math.sin(math.pi*v) for v in x]; product=math.prod(s)
        value+=product; laplacian=-3*math.pi**2*product
        for d in range(3): gradient[d]+=math.pi*math.cos(math.pi*x[d])*s[(d+1)%3]*s[(d+2)%3]
    elif kind!='linear':
        raise ValueError(kind)
    return value,gradient,laplacian


def mapping(x, warped=False):
    if not warped:
        return tuple(x),((1.,0.,0.),(0.,1.,0.),(0.,0.,1.))
    a,b,c=x
    return (a+.12*a*b*c,b+.06*a*c,c+.04*a*b),(
        (1+.12*b*c,.12*a*c,.12*a*b),(.06*c,1.,.06*a),(.04*b,.04*a,1.))


def determinant(a):
    return sum(a[0][j]*(a[1][(j+1)%3]*a[2][(j+2)%3]-a[1][(j+2)%3]*a[2][(j+1)%3]) for j in range(3))


def inverse_transpose(a):
    det=determinant(a); require(det>0,'Independent fixture has a nonpositive Jacobian')
    return [[(a[(i+1)%3][(j+1)%3]*a[(i+2)%3][(j+2)%3]-a[(i+1)%3][(j+2)%3]*a[(i+2)%3][(j+1)%3])/det
             for j in range(3)] for i in range(3)],det


@lru_cache(None)
def basis_1d(p,x):
    points=[i/p for i in range(p+1)]; values=[]; derivative=[]
    for i,xi in enumerate(points):
        values.append(math.prod((x-xj)/(xi-xj) for j,xj in enumerate(points) if j!=i))
        derivative.append(sum(math.prod((x-xk)/(xi-xk) for k,xk in enumerate(points) if k not in (i,j))/(xi-xj)
                              for j,xj in enumerate(points) if j!=i))
    return tuple(values),tuple(derivative)


@lru_cache(None)
def reference_quadrature(p):
    result=[]
    for z,wz in G5:
        vz,dz=basis_1d(p,z)
        for y,wy in G5:
            vy,dy=basis_1d(p,y)
            for x,wx in G5:
                vx,dx=basis_1d(p,x); shape=[]; gradient=[]
                for k in range(p+1):
                    for j in range(p+1):
                        for i in range(p+1):
                            shape.append(vx[i]*vy[j]*vz[k]);gradient.append((dx[i]*vy[j]*vz[k],vx[i]*dy[j]*vz[k],vx[i]*vy[j]*dz[k]))
                result.append(((x,y,z),tuple(shape),tuple(gradient),wx*wy*wz))
    return tuple(result)


def logical_nodes(p,shape):
    return [(i,j,k) for k in range(shape[2]*p+1) for j in range(shape[1]*p+1) for i in range(shape[0]*p+1)]


def physical_node(key,p,shape,warped=False):
    return mapping([key[d]/(p*shape[d]) for d in range(3)],warped)[0]


def cells(p,shape):
    for k in range(shape[2]):
        for j in range(shape[1]):
            for i in range(shape[0]):
                yield (i,j,k),[(i*p+a,j*p+b,k*p+c) for c in range(p+1) for b in range(p+1) for a in range(p+1)]


def physical_quadrature(p,shape,cell,warped=False):
    for ref,values,reference_grad,weight in reference_quadrature(p):
        logical=[(cell[d]+ref[d])/shape[d] for d in range(3)]; x,jac=mapping(logical,warped)
        inverse,det=inverse_transpose(jac)
        gradient=[tuple(sum(inverse[a][d]*g[d]*shape[d] for d in range(3)) for a in range(3)) for g in reference_grad]
        yield x,values,gradient,weight*det/math.prod(shape)


def write_mesh(path,shape,warped=False,rotate=True,xlength=1.):
    """Original cells remain Hex8; every second cell rotates its local frame."""
    keys=logical_nodes(1,shape); ids={key:9_007_199_254_740_993+7*i for i,key in enumerate(keys)}
    require(xlength>0 and math.isfinite(xlength),'Invalid fixture x extent')
    geometry={key:mapping([key[d]/shape[d] for d in range(3)],warped)[0] for key in keys}
    geometry={key:(xlength*point[0],point[1],point[2]) for key,point in geometry.items()}
    volumes=[];incident=defaultdict(list)
    for ci,(cell,_) in enumerate(cells(1,shape)):
        nodes=[tuple(cell[d]+corner[d] for d in range(3)) for corner in CORNERS]
        if rotate and ci%2:nodes=[nodes[v] for v in (1,2,3,0,5,6,7,4)]
        volumes.append((CELL_BASE+11*ci,nodes))
        for face in FACES:
            oriented=tuple(nodes[v] for v in face);incident[tuple(sorted(oriented))].append(oriented)
    surfaces=[]
    for entries in incident.values():
        require(len(entries) in (1,2),'Nonconforming independent fixture')
        if len(entries)==2:continue
        nodes=entries[0];tag=None
        for d in range(3):
            for end in (0,1):
                if all(node[d]==end*shape[d] for node in nodes):tag=2*d+end+1
        require(tag is not None,'Unclassified independent boundary');surfaces.append((tag,nodes))
    lines=['$MeshFormat','2.2 0 8','$EndMeshFormat','$PhysicalNames','7']
    lines += [f'2 {i+1} "{name}"' for i,name in enumerate(NAMES)]+['3 11 "hex"','$EndPhysicalNames','$Nodes',str(len(keys))]
    lines += [f'{ids[key]} '+ ' '.join(format(x,'.17g') for x in geometry[key]) for key in keys]
    lines += ['$EndNodes','$Elements',str(len(surfaces)+len(volumes))]
    lines += [f'{i+1} 3 2 {tag} {tag} '+' '.join(str(ids[v]) for v in nodes) for i,(tag,nodes) in enumerate(surfaces)]
    lines += [f'{identity} 5 2 11 11 '+' '.join(str(ids[v]) for v in nodes) for identity,nodes in volumes]
    lines += ['$EndElements',''];path.parent.mkdir(parents=True,exist_ok=True);path.write_text('\n'.join(lines))
    return dict(vertices=len(keys),cells=len(volumes),faces=len(surfaces),cell_ids=[v[0] for v in volumes])


def input_data(p,assembly,mode,manufactured=None):
    config=dict(degree=p,assembly=assembly,diffusivity=1.3)
    if manufactured:config['manufactured']=manufactured
    else:config['source']={'polynomial':[1.1,.7,-.3,.4,.2,.1,-.05,.12,.08,-.15]}
    boundary=[]
    for tag,name in enumerate(NAMES,1):
        if mode=='mixed':
            if tag==1:bc=dict(type='dirichlet',value={'polynomial':[.8,.2,-.1,.15,.05,0,.04,.03,0,0]})
            elif tag==2:bc=dict(type='neumann',value={'polynomial':[.6,-.1,.3,-.2,.02,.05,0,0,0,.06]})
            else:bc=dict(type='robin',coefficient=(.7,1.1,1.3,.9)[tag-3],value={'polynomial':[.2*tag,.03,.04*tag,-.05,0,.01,0,0,0,0]})
        else:bc=dict(type=mode) if manufactured else dict(type=mode,value=0.)
        boundary.append(dict(region=name,**bc))
    config['boundaries']=boundary;return config


def evaluate(data,x):
    return polynomial(data['polynomial'],x) if isinstance(data,dict) else float(data)


def dense_solve(matrix,rhs,fixed):
    n=len(rhs);free=[i for i in range(n) if i not in fixed];a=[[matrix[i][j] for j in free] for i in free]
    b=[rhs[i]-sum(matrix[i][j]*value for j,value in fixed.items()) for i in free]
    for k in range(len(free)):
        pivot=max(range(k,len(free)),key=lambda i:abs(a[i][k]));require(abs(a[pivot][k])>1e-13,'Singular independent dense system')
        a[k],a[pivot]=a[pivot],a[k];b[k],b[pivot]=b[pivot],b[k]
        for i in range(k+1,len(free)):
            multiplier=a[i][k]/a[k][k]
            if not multiplier:continue
            a[i][k]=0.
            for j in range(k+1,len(free)):a[i][j]-=multiplier*a[k][j]
            b[i]-=multiplier*b[k]
    result=[0.]*n
    for i,value in fixed.items():result[i]=value
    for k in range(len(free)-1,-1,-1):result[free[k]]=(b[k]-sum(a[k][j]*result[free[j]] for j in range(k+1,len(free))))/a[k][k]
    return result


def reference_system(p,shape,config):
    """GL5 on independent affine tensor cells, including all D/N/Robin traces."""
    keys=logical_nodes(p,shape);lookup={key:i for i,key in enumerate(keys)};size=len(keys)
    matrix=[[0.]*size for _ in range(size)];rhs=[0.]*size;mean=[0.]*size;fixed={};mu=config['diffusivity'];kind=config.get('manufactured')
    for cell,local_keys in cells(p,shape):
        ids=[lookup[key] for key in local_keys]
        for x,values,gradients,weight in physical_quadrature(p,shape,cell):
            source=-mu*exact(kind,x)[2] if kind else evaluate(config['source'],x)
            for a,row in enumerate(ids):
                rhs[row]+=weight*values[a]*source;mean[row]+=weight*values[a]
                for b,col in enumerate(ids):matrix[row][col]+=weight*mu*sum(gradients[a][d]*gradients[b][d] for d in range(3))
        for axis in range(3):
            other=[d for d in range(3) if d!=axis]
            for end in (0,1):
                if cell[axis]!=(shape[axis]-1 if end else 0):continue
                bc=config['boundaries'][2*axis+end]
                face_indices=[a for a,key in enumerate(local_keys) if key[axis]==end*shape[axis]*p]
                if bc['type']=='dirichlet':
                    for a in face_indices:
                        x=physical_node(local_keys[a],p,shape);fixed[ids[a]]=exact(kind,x)[0] if kind else evaluate(bc['value'],x)
                    continue
                robin=bc.get('coefficient',0.);area=1/(shape[other[0]]*shape[other[1]])
                for first,w1 in G5:
                    v1,_=basis_1d(p,first)
                    for second,w2 in G5:
                        v2,_=basis_1d(p,second);x=[0.]*3;x[axis]=float(end)
                        x[other[0]]=(cell[other[0]]+first)/shape[other[0]];x[other[1]]=(cell[other[1]]+second)/shape[other[1]]
                        if kind:e=exact(kind,x);value=mu*(1 if end else -1)*e[1][axis]+robin*e[0]
                        else:value=evaluate(bc['value'],x)
                        phi={a:v1[local_keys[a][other[0]]-cell[other[0]]*p]*v2[local_keys[a][other[1]]-cell[other[1]]*p] for a in face_indices}
                        for a in face_indices:
                            rhs[ids[a]]+=area*w1*w2*phi[a]*value
                            for b in face_indices:matrix[ids[a]][ids[b]]+=area*w1*w2*robin*phi[a]*phi[b]
    return keys,matrix,rhs,mean,fixed


def dense_reference(p,shape,config):
    keys,matrix,rhs,mean,fixed=reference_system(p,shape,config);natural=not fixed and not any(b.get('coefficient',0) for b in config['boundaries'])
    if natural:require(abs(sum(rhs))<2e-11*max(1.,sum(map(abs,rhs))),'Independent Neumann compatibility failed')
    values=dense_solve(matrix,rhs,dict(fixed) if not natural else {0:0.})
    if natural:
        shift=sum(m*v for m,v in zip(mean,values))/sum(mean);values=[v-shift for v in values]
    residual=math.sqrt(sum((sum(a*v for a,v in zip(matrix[i],values))-rhs[i])**2 for i in range(len(keys)) if i not in fixed))
    require(residual<2e-10,'Independent dense residual failed')
    lifted=[fixed[i] if i in fixed else b-sum(matrix[i][j]*value for j,value in fixed.items())
            for i,b in enumerate(rhs)]
    return dict(zip(keys,values)),dict(residual=residual,lifted_rhs_norm=math.sqrt(sum(b*b for b in lifted)),
        volume=sum(mean),integral=sum(m*v for m,v in zip(mean,values)))


def read_output(path,p,shape,warped=False):
    pieces=[path.parent/entry.attrib['Source'] for entry in ET.parse(path).findall('.//Piece')] if path.suffix=='.pvtu' else [path]
    expected={tuple(round(v,11) for v in physical_node(key,p,shape,warped)):key for key in logical_nodes(p,shape)}
    values={};samples={};owners={};counts=Counter();seen=set();duplicate=0.
    for path in pieces:
        root=ET.parse(path);points=[float(v) for v in root.find('.//Points/DataArray').text.split()]
        fields={a.attrib['Name']:a.text.split() if a.text else [] for a in root.findall('.//PointData/DataArray')}
        local=[]
        for i,raw in enumerate(fields['scalar']):
            position=tuple(points[3*i:3*i+3]);key=expected.get(tuple(round(v,11) for v in position));require(key is not None,'Unexpected high-order physical sample')
            value=float(raw);sample=int(fields['sample_id'][i]);owner=int(fields['owner'][i]);require(math.isfinite(value),'Nonfinite high-order value')
            dimension=sum(v%p!=0 for v in key);require(int(fields['entity_dimension'][i])==dimension,'Incorrect vertex/edge/face/cell identity')
            source_cell=int(fields['entity_source_cell'][i]);expected_cell=0
            if dimension==3:expected_cell=CELL_BASE+11*(key[0]//p+shape[0]*(key[1]//p+shape[1]*(key[2]//p)))
            require(source_cell==expected_cell,'Interior mode lost its exact imported cell ID')
            if key in values:
                duplicate=max(duplicate,abs(values[key]-value));require(samples[key]==sample and owners[key]==owner,'Shared entity identity/owner differs')
            values[key]=value;samples[key]=sample;owners[key]=owner;local.append(key)
        arrays={a.attrib['Name']:a.text.split() if a.text else [] for a in root.findall('.//Cells/DataArray')}
        metadata={a.attrib['Name']:a.text.split() if a.text else [] for a in root.findall('.//CellData/DataArray')};start=0
        connectivity=list(map(int,arrays['connectivity']))
        for end,kind,parent in zip(map(int,arrays['offsets']),map(int,arrays['types']),map(int,metadata['mesh_element_id'])):
            nodes=tuple(local[i] for i in connectivity[start:end]);start=end
            require(kind==12 and len(nodes)==8,'High-order visualization must contain explicit Hex8 sample subcells')
            identity=tuple(sorted(nodes));require(identity not in seen,'Duplicate visual subcell');seen.add(identity);counts[parent]+=1
            require(all(max(v[d] for v in nodes)-min(v[d] for v in nodes)==1 for d in range(3)),'Visualization connectivity skipped a Qp node')
    require(set(values)==set(logical_nodes(p,shape)) and len(set(samples.values()))==len(values),'Incorrect global Qp field dimension or duplicated sample identity')
    require(counts==Counter({CELL_BASE+11*i:p**3 for i in range(math.prod(shape))}),'Visual subcells lost their parent PDE cell identities/counts')
    require(duplicate<TOLERANCE,'Owner and ghost physical samples differ')
    return dict(values=values,samples=samples,duplicate_max_abs=duplicate,subcells=len(seen))


def independent_errors(values,p,shape,kind,warped=False,normalize=False):
    integral=volume=exact_integral=0.
    for cell,keys in cells(p,shape):
        coefficients=[values[key] for key in keys]
        for x,phi,_,weight in physical_quadrature(p,shape,cell,warped):
            integral+=weight*sum(a*b for a,b in zip(phi,coefficients));volume+=weight;exact_integral+=weight*exact(kind,x)[0]
    shift=exact_integral/volume if normalize else 0.;l2=h1=0.
    for cell,keys in cells(p,shape):
        coefficients=[values[key] for key in keys]
        for x,phi,gradient,weight in physical_quadrature(p,shape,cell,warped):
            e=exact(kind,x);field=sum(a*b for a,b in zip(phi,coefficients));g=[sum(a[d]*b for a,b in zip(gradient,coefficients)) for d in range(3)]
            l2+=weight*(field-e[0]+shift)**2;h1+=weight*sum((a-b)**2 for a,b in zip(g,e[1]))
    nodal=max(abs(value-exact(kind,physical_node(key,p,shape,warped))[0]+shift) for key,value in values.items())
    return dict(volume=volume,integral=integral,l2=math.sqrt(l2),h1=math.sqrt(h1),nodal_max_abs=nodal)


class Runner:
    def __init__(self,args):
        self.args=args;self.work=args.work.resolve();require(not self.work.exists() or not any(self.work.iterdir()),'Use an empty work directory; preserve previous failures')
        self.work.mkdir(parents=True,exist_ok=True)
        self.evidence=dict(status='running',checks=args.checks,case_pattern=args.case_pattern,binary_sha256=digest(args.executable),script_sha256=digest(__file__),commands=[],results=[]);self.store()

    def selected(self,label):
        return re.search(self.args.case_pattern,label) is not None

    def store(self):
        (self.work/'evidence.json').write_text(json.dumps(self.evidence,indent=2,allow_nan=False)+'\n')

    def command(self,argv,path,error=None):
        record=dict(argv=list(map(str,argv)),log=str(path),expected_error=error,status='running');self.evidence['commands'].append(record);self.store()
        result=subprocess.run(record['argv'],cwd=ROOT,text=True,stdout=subprocess.PIPE,stderr=subprocess.STDOUT,timeout=180)
        path.parent.mkdir(parents=True,exist_ok=True);path.write_text(result.stdout);record.update(returncode=result.returncode,status='failed');self.store()
        require((result.returncode!=0 and error in result.stdout) if error else result.returncode==0,f'Command failed: {result.stdout[-5000:]}')
        if error:require('status=success' not in result.stdout,'Rejected input published success')
        record['status']='passed';self.store();return result.stdout

    def prepare(self,label,p,assembly,shape,ranks,mode,kind=None,warped=False):
        folder=self.work/label;folder.mkdir();mesh=folder/'mesh.msh';write_mesh(mesh,shape,warped)
        config=dict(mesh=str(mesh),output=str(folder/'solution.vtu'),scalar3d=input_data(p,assembly,mode,kind),
            solver=dict(relative_tolerance=2e-12,absolute_tolerance=1e-12,maximum_iterations=1500))
        case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n');partition=folder/'partition'
        self.command([self.args.executable,'-case',case,'-prepare',partition,'-parts',ranks],folder/'prepare.log')
        return dict(label=label,p=p,assembly=assembly,shape=shape,ranks=ranks,mode=mode,kind=kind,warped=warped,folder=folder,config=config,partition=partition)

    def solve(self,problem,iteration=0,inspect=False,profile=False):
        folder=problem['folder']/f'run-{iteration}';folder.mkdir();config=dict(problem['config']);config['output']=str(folder/'solution.vtu')
        case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n')
        argv=[self.args.mpiexec,'-n',problem['ranks'],self.args.executable,'-case',case,'-partition',problem['partition']]
        if inspect:argv+=['-inspect']
        profile_path=folder/'petsc-events.csv'
        if profile:argv+=['-log_view',f':{profile_path}:ascii_csv']
        text=self.command(argv,folder/'solve.log')
        if inspect:
            require(not list(folder.glob('solution*')),'Inspect published a physical field');return text
        lines=[line for line in text.splitlines() if line.startswith('scalar_hex ')];require(len(lines)==1,'Expected one high-order solver receipt')
        metrics={}
        for entry in lines[0].split()[1:]:
            key,value=entry.split('=',1)
            try:metrics[key]=float(value)
            except ValueError:metrics[key]=value
        require(metrics.get('status')=='success','High-order solve did not report success')
        require(metrics['assembly']==problem['assembly'] and metrics['degree']==problem['p'],'Wrong high-order execution path')
        require(metrics['dofs']==math.prod(problem['p']*s+1 for s in problem['shape']),'Wrong algebra dimension')
        require(metrics['true_residual']<=max(1e-12,2e-12*metrics['rhs_norm']),'True residual exceeds public acceptance')
        if problem['assembly']=='partial_assembly':require(metrics['high_matrix_nonzeros']==0,'Partial assembly materialized a high-order sparse matrix')
        else:require(metrics['high_matrix_nonzeros']>metrics['dofs'],'Assembled path lacks its matrix')
        if profile:metrics['petsc_events_by_rank']=read_profile(profile_path,problem['ranks'])
        data=read_output(folder/('solution.pvtu' if problem['ranks']>1 else 'solution.vtu'),problem['p'],problem['shape'],problem['warped'])
        return data,metrics

    def record(self,label,**data):
        self.evidence['results'].append(dict(case=label,**data));self.store()


def gap(a,b):
    require(a.keys()==b.keys(),'Field identities differ');return max(abs(a[key]-b[key]) for key in a)


def run_numerical(runner):
    peers={};reference={};contract_problem=None
    for p in (2,3):
        expected,ref=dense_reference(p,(2,1,1),input_data(p,'assembled','mixed'));reference[p]=expected
        for assembly in ('assembled','partial_assembly'):
            for ranks in (1,2):
                label=f'mixed-p{p}-{assembly}-mpi{ranks}'
                if not runner.selected(label):continue
                problem=runner.prepare(label,p,assembly,(2,1,1),ranks,'mixed')
                data,metrics=runner.solve(problem);error=gap(data['values'],expected);require(error<TOLERANCE,'Qp solve differs from independent dense GL5 D/N/Robin solve')
                rhs_error=abs(metrics['rhs_norm']-ref['lifted_rhs_norm'])
                require(rhs_error<2e-12*max(1.,ref['lifted_rhs_norm']),'Constrained high-order RHS differs from independent lifting')
                peers[p,assembly,ranks]=data
                if p==3 and assembly=='partial_assembly' and ranks==2:contract_problem=problem
                runner.record(label,dense_max_abs=error,lifted_rhs_norm_error=rhs_error,independent_reference=ref,diagnostics=metrics,duplicate_max_abs=data['duplicate_max_abs'])
        for mode,warped in (('dirichlet',True),('neumann',False)):
            kind='quadratic' if p==2 else 'cubic'
            for assembly in ('assembled','partial_assembly'):
                label=f'{mode}-p{p}-{assembly}'
                if not runner.selected(label):continue
                problem=runner.prepare(label,p,assembly,(2,1,1),2,mode,kind,warped)
                data,metrics=runner.solve(problem);errors=independent_errors(data['values'],p,(2,1,1),kind,warped,mode=='neumann')
                require(max(errors['l2'],errors['h1'],errors['nodal_max_abs'])<2e-8,'Polynomial high-order patch failed')
                if mode=='neumann':require(abs(errors['integral'])<2e-9 and metrics['nullspace']==1 and metrics['coarse_pin']==1,'Pure Neumann physical volume gauge failed')
                runner.record(label,independent_errors=errors,diagnostics=metrics,duplicate_max_abs=data['duplicate_max_abs'])
        convergence=[]
        for size in (2,4,8):
            shape=(size,)*3;label=f'sine-p{p}-n{size}'
            if not runner.selected(label):continue
            problem=runner.prepare(label,p,'partial_assembly',shape,2,'dirichlet','sine')
            data,metrics=runner.solve(problem);errors=independent_errors(data['values'],p,shape,'sine');convergence.append(errors)
            runner.record(label,independent_errors=errors,diagnostics=metrics)
        if len(convergence)==3:
            rates={name:[math.log(a[name]/b[name],2) for a,b in zip(convergence,convergence[1:])] for name in ('l2','h1')}
            require(min(rates['l2'])>p+.65 and min(rates['h1'])>p-.25,'High-order MMS convergence does not match the degree')
            runner.evidence.setdefault('convergence',{})[str(p)]=rates;runner.store()
    comparisons={}
    for p in (2,3):
        if (p,'assembled',1) not in peers:continue
        base=peers[p,'assembled',1]
        for assembly in ('assembled','partial_assembly'):
            for ranks in (1,2):
                if (p,assembly,ranks) not in peers:continue
                other=peers[p,assembly,ranks];difference=gap(base['values'],other['values'])
                require(difference<TOLERANCE and base['samples']==other['samples'],'MPI/assembly changed fields or stable sample identities')
                comparisons[f'p{p}-{assembly}-mpi{ranks}']=difference
    runner.evidence['comparisons']=comparisons;runner.store()
    if contract_problem is not None:run_contracts(runner,contract_problem)


def run_contracts(runner,problem):
    text=runner.solve(problem,'inspect',True)
    plans=[json.loads(line.split('=',1)[1]) for line in text.splitlines() if line.startswith('problem_plan=')]
    require(len(plans)==1 and 'status=validated' in text,'Missing native high-order inspection plan');plan=plans[0]
    require(plan['native_entry']=='solve_scalar_hex' and plan['operator']=='partial_assembly' and plan['fields'][0]['dofs']==112 and
            plan['mesh']['cell_types']=={'Hex8':2} and plan['graph_entries']==0 and plan['constraints']==16,
            'Inspection does not describe the prepared native high-order problem')
    runner.record('inspect-p3-partial',operator=plan['operator'],dofs=112,constraints=16,graph_entries=0)
    folder=runner.work/'absent-boundary';folder.mkdir()
    config=json.loads(json.dumps(problem['config']));config['output']=str(folder/'solution.vtu')
    config['scalar3d']['boundaries'].append(dict(region='987654',type='dirichlet',value=0.))
    case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n')
    for mode in ('inspect','solve'):
        argv=[runner.args.mpiexec,'-n',2,runner.args.executable,'-case',case,'-partition',problem['partition']]
        if mode=='inspect':argv+=['-inspect']
        text=runner.command(argv,folder/f'{mode}.log','Configured Hex boundary is absent from the mesh: 987654')
        require('status=validated' not in text and not list(folder.glob('solution*')),'Unused Hex boundary produced output')
        runner.record(f'absent-boundary-{mode}',ranks=2,expected_rejection='unused region 987654')
    for label,degree,needle in (('wrong-prepared-degree',2,'Invalid or mismatching scalar_hex_qp partition data'),
                                 ('q1-partial-rejected',1,'partial_assembly requires Hex degree 2 or 3')):
        folder=runner.work/label;folder.mkdir();config=json.loads(json.dumps(problem['config']));config['scalar3d']['degree']=degree
        config['output']=str(folder/'solution.vtu');case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n')
        runner.command([runner.args.mpiexec,'-n',2,runner.args.executable,'-case',case,'-partition',problem['partition']],folder/'reject.log',needle)
        require(not list(folder.glob('solution*')),'Rejected high-order case published output');runner.record(label,expected_rejection=needle)
    folder=runner.work/'prism-high-order-rejected';folder.mkdir();mesh=folder/'prism.msh'
    points=((0,0,0),(1,0,0),(0,1,0),(0,0,1),(1,0,1),(0,1,1))
    facets=((0,2,1),(3,4,5),(0,1,4,3),(1,2,5,4),(2,0,3,5))
    lines=['$MeshFormat','2.2 0 8','$EndMeshFormat','$Nodes','6']+[f'{i+1} {x} {y} {z}' for i,(x,y,z) in enumerate(points)]+['$EndNodes','$Elements','6']
    lines += [f'{i+1} {2 if len(face)==3 else 3} 2 {i+1} {i+1} '+' '.join(str(v+1) for v in face) for i,face in enumerate(facets)]
    lines += ['6 6 2 11 11 1 2 3 4 5 6','$EndElements',''];mesh.write_text('\n'.join(lines))
    config=json.loads(json.dumps(problem['config']));config['mesh']=str(mesh);config['output']=str(folder/'solution.vtu')
    case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n')
    runner.command([runner.args.executable,'-case',case,'-prepare',folder/'partition','-parts',1],folder/'reject.log','High-order scalar partitions require Hex8 geometry')
    require(not (folder/'partition/manifest.yaml').exists(),'Unsupported high-order topology published a manifest')
    runner.record('prism-high-order-rejected',expected_rejection='High-order scalar partitions require Hex8 geometry')
    folder=runner.work/'global-integral-overflow-rejected';folder.mkdir();mesh=folder/'mesh.msh';write_mesh(mesh,(4,2,2),xlength=2.)
    scalar=input_data(2,'partial_assembly','dirichlet');scalar['source']=1e308
    config=dict(mesh=str(mesh),output=str(folder/'solution.vtu'),scalar3d=scalar)
    case=folder/'case.json';case.write_text(json.dumps(config,indent=2)+'\n');partition=folder/'partition'
    runner.command([runner.args.executable,'-case',case,'-prepare',partition,'-parts',2],folder/'prepare.log')
    text=runner.command([runner.args.mpiexec,'-n',2,runner.args.executable,'-case',case,'-partition',partition,'-inspect'],
        folder/'reject.log','Nonfinite global high-order Hex diagnostic integral')
    require('status=validated' not in text and not list(folder.glob('solution*')),'Nonfinite global source passed inspect or published a field')
    runner.record('global-integral-overflow-rejected',expected_rejection='Nonfinite global high-order Hex diagnostic integral',ranks=2,source=1e308,volume=2.)


def read_profile(path, ranks):
    # PETSc event times are inclusive. Coarse and fine MatMult both contribute.
    events={'KSPSolve','MatMult','PCApply','VecScatterBegin','VecScatterEnd'}
    profile={event:{} for event in events}
    with path.open(newline='') as stream:
        for row in csv.DictReader(stream):
            name=row['Event Name']
            if row['Stage Name']=='Main Stage' and name in events:
                profile[name][int(row['Rank'])]={
                    key:float(row[key]) for key in ('Count','Time','Num Messages','Message Length','Num Reductions')}
    for name,records in profile.items():
        require(set(records)==set(range(ranks)),f'Missing PETSc rank/event data for {name}')
        for record in records.values():
            require(record['Count']>0 and all(math.isfinite(x) and x>=0 for x in record.values()),
                    f'Invalid PETSc event data for {name}')
    return profile


def run_measurements(runner):
    groups={};peers={}
    for p in (2,3):
        for assembly in ('assembled','partial_assembly'):
            label=f'measure-p{p}-{assembly}'
            if not runner.selected(label):continue
            problem=runner.prepare(label,p,assembly,(4,4,4),2,'dirichlet','sine');measurements=[];first=None
            for repeat in range(3):
                data,metrics=runner.solve(problem,repeat,profile=True)
                if first is not None:require(gap(first,data['values'])<TOLERANCE,'Repeated solve changed the result')
                else:first=data['values']
                require(all(math.isfinite(metrics[name]) and metrics[name]>=0 for name in ('setup_seconds_max','solve_seconds_max','output_seconds_max','total_seconds_max','geometry_qdata_seconds_max','graph_operator_seconds_max','pc_ksp_setup_seconds_max','residual_matmult_seconds_max','field_write_seconds_max','max_rank_peak_rss_bytes')),'Invalid observed measurement')
                measurements.append({name:metrics[name] for name in ('setup_seconds_max','solve_seconds_max','output_seconds_max','total_seconds_max','geometry_qdata_seconds_max','graph_operator_seconds_max','pc_ksp_setup_seconds_max','residual_matmult_seconds_max','field_write_seconds_max','petsc_events_by_rank','iterations','max_rank_peak_rss_bytes',
                    'qdata_and_cell_storage_bytes_estimate','high_matrix_nonzeros','coarse_matrix_nonzeros','interpolation_nonzeros','true_residual','rhs_norm')})
                runner.record(f'{label}-repeat{repeat+1}',diagnostics=metrics)
            groups[label]=measurements;peers[p,assembly]=first
        if (p,'assembled') in peers and (p,'partial_assembly') in peers:
            require(gap(peers[p,'assembled'],peers[p,'partial_assembly'])<TOLERANCE,'Measured assembled and PA solves differ')
    runner.evidence['measurements']=groups;runner.evidence['measurement_scope']='Three fresh solve processes per mode/degree, MPI2, 64 original Hex8 cells; process RSS is a peak, qdata storage is an estimate. No speed assertion.';runner.store()


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--executable','--exe',dest='executable',required=True)
    parser.add_argument('--mpiexec',required=True);work=parser.add_mutually_exclusive_group(required=True)
    work.add_argument('--work',type=Path)
    work.add_argument('--work-parent',type=Path,help='Create a fresh result directory for each CTest invocation')
    parser.add_argument('--checks',choices=('numerical','measurements','all'),default='all')
    parser.add_argument('--case-pattern',default='.*',help='Explicit diagnostic subset regex; default runs the full qualification')
    args=parser.parse_args()
    if args.work_parent is not None:
        args.work_parent.mkdir(parents=True,exist_ok=True)
        args.work=Path(tempfile.mkdtemp(prefix='run-',dir=args.work_parent))
    runner=Runner(args)
    try:
        if args.checks in ('numerical','all'):run_numerical(runner)
        if args.checks in ('measurements','all'):run_measurements(runner)
        require(digest(args.executable)==runner.evidence['binary_sha256'],'Candidate executable changed during validation')
        runner.evidence['status']='passed'
    except Exception as error:
        runner.evidence.update(status='failed',error=str(error),traceback=traceback.format_exc());raise
    finally:runner.store()
    print(json.dumps(dict(status='passed',cases=len(runner.evidence['results']),commands=len(runner.evidence['commands']))))


if __name__=='__main__':main()
