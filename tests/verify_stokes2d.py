"""Independent GL5 Taylor--Hood solve, pressure spectrum and field qualification.

Pure Python dense elimination, Cholesky and symmetric Jacobi iteration require
no numerical package or production kernel. Inf-sup qualification counts every
pressure zero mode before removing the single permitted constant; P1/P1 is an
explicit unstable negative control. All published errors use physical sampled
velocity and P1 pressure, independently of the production coefficient basis.
"""
import argparse
import copy
import json
import math
from pathlib import Path
import traceback
import xml.etree.ElementTree as ET

from verification_workdir import parse_work_args

from verify_scalar_capacity import quadrature, solve_dense
from verify_scalar_materials import Runner, generate, require


def exact(kind, x, y, mu=1.):
    if kind == 'patch':
        return ((1+x*x+2*x*y, 2-2*x*y-y*y), ((2*x+2*y, 2*x), (-2*y, -2*x-2*y)),
                x+2*y-1.5, (1-2*mu, 2+2*mu))
    pi = math.pi; sx = math.sin(pi*x); sy = math.sin(pi*y)
    cx = math.cos(2*pi*x); cy = math.cos(2*pi*y); tx = math.sin(2*pi*x); ty = math.sin(2*pi*y)
    return ((1+pi*sx*sx*ty, 2-pi*tx*sy*sy),
            ((pi*pi*tx*ty, 2*pi*pi*sx*sx*cy), (-2*pi*pi*cx*sy*sy, -pi*pi*tx*ty)),
            sx*math.cos(pi*y),
            (-2*mu*pi**3*(2*cx-1)*ty+pi*math.cos(pi*x)*math.cos(pi*y),
             -2*mu*pi**3*tx*(1-2*cy)-pi*sx*sy))


def fixture(n, degree=2):
    vertices = {(j*(n+1)+i,)*2: (i/n, j/n, 0.) for j in range(n+1) for i in range(n+1)}
    points = dict(vertices); cells = []
    for j in range(n):
        for i in range(n):
            a = j*(n+1)+i; b = a+1; d = a+n+1; c = d+1
            for tri in ((a, b, c), (a, c, d)):
                keys = [(v, v) for v in tri]
                if degree == 2:
                    for k in range(3):
                        first, second = tri[k], tri[(k+1)%3]; edge = tuple(sorted((first, second)))
                        points[edge] = tuple((u+v)/2 for u, v in zip(vertices[(first, first)], vertices[(second, second)]))
                        keys.append(edge)
                cells.append(dict(kind=22 if degree == 2 else 5, keys=keys, points=[points[key] for key in keys]))
    return dict(points=points, cells=cells)


def physical_basis(cell, nodal, gradient, basis):
    if cell['kind'] == 5:
        return list(nodal), list(gradient), list(nodal)
    pressure = [nodal[i]+.5*(nodal[3+i]+nodal[3+(i+2)%3]) for i in range(3)]
    values = list(nodal); derivatives = list(gradient)
    if basis == 'hierarchical':
        for i in range(3):
            values[i] = pressure[i]
            derivatives[i] = tuple(gradient[i][a]+.5*(gradient[3+i][a]+gradient[3+(i+2)%3][a]) for a in range(2))
    return values, derivatives, pressure


def assemble(data, basis='nodal', kind='patch', mu=1.):
    keys = sorted(data['points']); vertices = [key for key in keys if key[0] == key[1]]
    index = {key: i for i, key in enumerate(keys)}; pindex = {key: i for i, key in enumerate(vertices)}
    nv = 2*len(keys); np = len(vertices)
    a = [[0.]*nv for _ in range(nv)]; b = [[0.]*nv for _ in range(np)]
    mass = [[0.]*np for _ in range(np)]; force = [0.]*nv; mean = [0.]*np
    for cell in data['cells']:
        ids = [index[key] for key in cell['keys']]; pids = [pindex[key] for key in cell['keys'][:3]]
        for x, y, nodal, gradients, weight in quadrature(cell):
            values, g, q = physical_basis(cell, nodal, gradients, basis)
            source = exact(kind, x, y, mu)[3]
            # Form symmetric gradients directly; the C++ kernel uses the
            # expanded component formula, independently of this contraction.
            strain = []
            for dx, dy in g:
                strain.extend(((dx, 0., .5*dy), (0., dy, .5*dx)))
            for i, vi in enumerate(ids):
                for c in range(2):
                    row = 2*vi+c; strain_i = strain[2*i+c]
                    force[row] += weight*values[i]*source[c]
                    for j, vj in enumerate(ids):
                        for d in range(2):
                            strain_j = strain[2*j+d]
                            a[row][2*vj+d] += 2*mu*weight*(strain_i[0]*strain_j[0]+strain_i[1]*strain_j[1]+2*strain_i[2]*strain_j[2])
                    for j, pj in enumerate(pids):
                        b[pj][row] -= weight*q[j]*g[i][c]
            for i, pi in enumerate(pids):
                mean[pi] += weight*q[i]
                for j, pj in enumerate(pids):
                    mass[pi][pj] += weight*q[i]*q[j]
    fixed = {}
    for key, i in index.items():
        x, y, _ = data['points'][key]
        if min(abs(x), abs(x-1), abs(y), abs(y-1)) > 1e-13:
            continue
        value = list(exact(kind, x, y, mu)[0])
        if basis == 'hierarchical' and key[0] != key[1]:
            for vertex in key:
                endpoint = exact(kind, *data['points'][(vertex, vertex)][:2], mu)[0]
                value = [u-.5*v for u, v in zip(value, endpoint)]
        for c in range(2):
            fixed[2*i+c] = value[c]
    return dict(keys=keys, vertices=vertices, a=a, b=b, mass=mass, mean=mean, force=force, fixed=fixed,
                free=[i for i in range(nv) if i not in fixed])


def direct_reference(data, basis='nodal', kind='patch', mu=1.):
    system = assemble(data, basis, kind, mu); free = system['free']; np = len(system['vertices']); nf = len(free)
    size = nf+np+1; matrix = [[0.]*size for _ in range(size)]; rhs = [0.]*size
    for i, row in enumerate(free):
        rhs[i] = system['force'][row]-sum(system['a'][row][j]*v for j, v in system['fixed'].items())
        for j, col in enumerate(free): matrix[i][j] = system['a'][row][col]
        for j in range(np): matrix[i][nf+j] = system['b'][j][row]
    for i in range(np):
        rhs[nf+i] = -sum(system['b'][i][j]*v for j, v in system['fixed'].items())
        for j, col in enumerate(free): matrix[nf+i][j] = system['b'][i][col]
        matrix[nf+i][-1] = matrix[-1][nf+i] = system['mean'][i]
    result = solve_dense(matrix, rhs, {})
    velocity = [0.]*(2*len(system['keys']))
    for i, value in system['fixed'].items(): velocity[i] = value
    for i, row in enumerate(free): velocity[row] = result[i]
    pressure = {key: result[nf+i] for i, key in enumerate(system['vertices'])}
    raw = {key: tuple(velocity[2*i:2*i+2]) for i, key in enumerate(system['keys'])}; sampled = {}
    for key in system['keys']:
        value = list(raw[key])
        if basis == 'hierarchical' and key[0] != key[1]:
            for vertex in key: value = [u+.5*v for u, v in zip(value, raw[(vertex, vertex)])]
        sampled[key] = (*value, .5*sum(pressure[(vertex, vertex)] for vertex in key))
    require(abs(result[-1]) < 2e-10, 'Mean constraint repaired an incompatible continuity equation')
    return sampled, raw


def cholesky(matrix):
    count = len(matrix); lower = [[0.]*count for _ in matrix]
    for i in range(count):
        for j in range(i+1):
            value = matrix[i][j]-sum(lower[i][k]*lower[j][k] for k in range(j))
            if i == j:
                require(value > 0, 'Inf-sup velocity energy or pressure mass is not positive definite')
                lower[i][j] = math.sqrt(value)
            else: lower[i][j] = value/lower[j][j]
    return lower


def lower_solve(lower, rhs):
    value = []
    for i, row in enumerate(lower): value.append((rhs[i]-sum(row[j]*value[j] for j in range(i)))/row[i])
    return value


def jacobi_eigenvalues(matrix):
    a = copy.deepcopy(matrix); count = len(a)
    for sweep in range(60):
        largest = max((abs(a[i][j]) for i in range(count) for j in range(i)), default=0.)
        if largest < 2e-13*max(1., max(abs(a[i][i]) for i in range(count))):
            return sorted(a[i][i] for i in range(count))
        for p in range(count):
            for q in range(p+1, count):
                apq = a[p][q]
                if abs(apq) < 1e-15: continue
                tau = (a[q][q]-a[p][p])/(2*apq)
                tangent = math.copysign(1., tau)/(abs(tau)+math.sqrt(1+tau*tau))
                cosine = 1/math.sqrt(1+tangent*tangent); sine = tangent*cosine
                a[p][p] -= tangent*apq; a[q][q] += tangent*apq; a[p][q] = a[q][p] = 0.
                for k in range(count):
                    if k in (p, q): continue
                    akp, akq = a[k][p], a[k][q]
                    a[k][p] = a[p][k] = cosine*akp-sine*akq
                    a[k][q] = a[q][k] = sine*akp+cosine*akq
    raise AssertionError('Independent symmetric Jacobi iteration failed to converge')


def inf_sup(data, basis='nodal', require_stable=True):
    system = assemble(data, basis); free = system['free']
    energy = [[system['a'][i][j] for j in free] for i in free]
    lower = cholesky(energy)
    # C=B*L_A^{-T}; S=C*C^T. No velocity inverse is formed.
    c = [lower_solve(lower, [row[j] for j in free]) for row in system['b']]
    schur = [[sum(x*y for x, y in zip(a, b)) for b in c] for a in c]
    constant_residual = max(abs(sum(row)) for row in schur)
    require(constant_residual < 2e-11, 'Constant pressure is not the sole intended Schur null vector')
    pressure_lower = cholesky(system['mass']); count = len(schur)
    # First solve columns, then rows: L_M^{-1} S L_M^{-T}.
    columns = [lower_solve(pressure_lower, [schur[i][j] for i in range(count)]) for j in range(count)]
    left = [[columns[j][i] for j in range(count)] for i in range(count)]
    whitened = [lower_solve(pressure_lower, row) for row in left]
    eigenvalues = jacobi_eigenvalues(whitened)
    threshold = 2e-9*max(1., max(abs(v) for v in eigenvalues))
    zeros = sum(abs(v) <= threshold for v in eigenvalues)
    require(min(eigenvalues) > -threshold, 'Independent Schur spectrum became indefinite')
    if require_stable:
        require(zeros == 1, f'Taylor-Hood has {zeros} pressure zero modes; expected only the constant')
        require(eigenvalues[1] > .0025, 'Taylor-Hood fixture inf-sup constant fell below .05')
    else: require(zeros > 1, 'P1/P1 negative control failed to expose extra pressure zero modes')
    return dict(pressure_dimension=count,velocity_free_dimension=len(free),zero_modes=zeros,
                beta=math.sqrt(eigenvalues[1]) if zeros == 1 else 0.,
                smallest_eigenvalues=eigenvalues[:min(10,count)],constant_residual=constant_residual)


def read_output(path, n):
    paths = ([path.parent/p.attrib['Source'] for p in ET.parse(path).getroot().findall('.//Piece')]
             if path.suffix == '.pvtu' else [path])
    result = dict(points={}, fields={}, coefficients={}, cells=[]); seen_cells = set(); duplicate = 0.
    for piece_path in paths:
        piece = ET.parse(piece_path).getroot().find('.//Piece')
        def numbers(element, integer=False):
            require(element is not None and element.get('format', 'ascii') == 'ascii', 'Expected readable ASCII sampled output')
            return [(int if integer else float)(v) for v in element.text.split()]
        coordinates = numbers(piece.find('./Points/DataArray')); pointdata = {e.attrib['Name']:e for e in piece.findall('./PointData/DataArray')}
        first = numbers(pointdata['entity_first'], True); second = numbers(pointdata['entity_second'], True)
        keys = list(zip(first, second)); velocity = numbers(pointdata['velocity']); pressure = numbers(pointdata['pressure'])
        raw = numbers(pointdata['velocity_coefficient']); require(len(velocity)==len(raw)==3*len(keys), 'Incorrect vector output components')
        for i, key in enumerate(keys):
            point = tuple(coordinates[3*i:3*i+3]); field = (velocity[3*i],velocity[3*i+1],pressure[i]); coefficient = tuple(raw[3*i:3*i+2])
            require(all(math.isfinite(v) for v in (*point,*field,*coefficient)), 'Non-finite mixed output')
            if key in result['fields']:
                duplicate = max(duplicate, *(abs(a-b) for a,b in zip(field,result['fields'][key])))
                require(point == result['points'][key], 'Shared Stokes entity geometry disagrees')
            result['points'][key] = point; result['fields'][key] = field; result['coefficients'][key] = coefficient
        cells = {e.attrib['Name']:e for e in piece.findall('./Cells/DataArray')}
        connectivity = numbers(cells['connectivity'], True); offsets = numbers(cells['offsets'], True); types = numbers(cells['types'], True); start = 0
        for end, kind in zip(offsets, types):
            ids = connectivity[start:end]; start = end; ck = [keys[i] for i in ids]
            require(kind==22 and len(ck)==6, 'Stokes output lost its quadratic triangle topology')
            identity = tuple(sorted(ck[:3]));require(identity not in seen_cells, 'A cell was integrated/published on multiple ranks');seen_cells.add(identity)
            result['cells'].append(dict(kind=22, keys=ck, points=[result['points'][key] for key in ck]))
    require(len(result['points'])==(2*n+1)**2 and len(result['cells'])==2*n*n, 'Unexpected mixed field/entity counts')
    require(duplicate < 2e-9, 'Owner/ghost sampled fields disagree');result['duplicate_max_abs']=duplicate
    return result


def independent_errors(data, kind, mu=1.):
    error = dict(velocity_l2=0.,velocity_h1=0.,pressure_l2=0.,divergence_l2=0.,pressure_integral=0.,area=0.)
    for cell in data['cells']:
        values = [data['fields'][key] for key in cell['keys']]
        for x,y,shape,gradient,weight in quadrature(cell):
            pressure = [shape[i]+.5*(shape[3+i]+shape[3+(i+2)%3]) for i in range(3)]
            u = [sum(n*v[a] for n,v in zip(shape,values)) for a in range(2)]
            g = [[sum(d[b]*v[a] for d,v in zip(gradient,values)) for b in range(2)] for a in range(2)]
            p = sum(q*values[i][2] for i,q in enumerate(pressure)); target = exact(kind,x,y,mu)
            error['velocity_l2'] += weight*sum((a-b)**2 for a,b in zip(u,target[0]))
            error['velocity_h1'] += weight*sum((g[a][b]-target[1][a][b])**2 for a in range(2) for b in range(2))
            error['pressure_l2'] += weight*(p-target[2])**2
            error['divergence_l2'] += weight*(g[0][0]+g[1][1])**2
            error['pressure_integral'] += weight*p; error['area'] += weight
    for name in ('velocity_l2','velocity_h1','pressure_l2','divergence_l2'): error[name]=math.sqrt(error[name])
    require(abs(error['pressure_integral'])<2e-9 and abs(error['area']-1)<2e-12, 'Physical pressure mean or area is incorrect')
    return error


def check_representation(data, basis):
    maximum = 0.; edge_difference = 0.
    for key, raw in data['coefficients'].items():
        value = list(raw)
        if key[0]!=key[1]:
            expected_pressure = .5*sum(data['fields'][(v,v)][2] for v in key)
            maximum = max(maximum,abs(data['fields'][key][2]-expected_pressure))
            edge_difference = max(edge_difference,*(abs(a-b) for a,b in zip(raw,data['fields'][key][:2])))
            if basis=='hierarchical':
                for vertex in key: value=[u+.5*v for u,v in zip(value,data['coefficients'][(vertex,vertex)])]
        maximum=max(maximum,*(abs(a-b) for a,b in zip(value,data['fields'][key][:2])))
    require(maximum<2e-9,'Coefficient-to-physical sampling or P1 edge pressure interpolation failed')
    if basis=='hierarchical': require(edge_difference>.1,'Hierarchical output is only a renamed nodal coefficient array')
    else: require(edge_difference==0.,'Nodal velocity output changed coefficients')
    return dict(sampling_max_abs=maximum,hierarchical_edge_coefficient_difference=edge_difference)


def explicit_patch(basis):
    value=[dict(polynomial=[1.,0.,0.,1.,2.,0.]),dict(polynomial=[2.,0.,0.,0.,-2.,-1.])]
    return dict(viscosity=1.,velocity_basis=basis,source=[-1.,4.],boundaries=[
        dict(region=side,type='velocity',value=copy.deepcopy(value)) for side in ('left','right','bottom','top')])


def run_problem(runner,label,n,ranks,basis,kind,explicit=False):
    folder=runner.work/label; path=generate(folder,n,'tri','2.2',False,ranks==2)
    cfg=dict(mesh=str((folder/'mesh.msh').resolve()),output=str((folder/'solution.vtu').resolve()),
        stokes2d=explicit_patch(basis) if explicit else dict(viscosity=1.,velocity_basis=basis,manufactured=kind),
        solver=dict(relative_tolerance=2e-12,absolute_tolerance=1e-12,maximum_iterations=1000))
    path.write_text(json.dumps(cfg,indent=2)+'\n');partition=folder/'part'
    runner.command([runner.args.executable,'-case',path,'-prepare',partition,'-parts',ranks],folder/'prepare.log')
    text=runner.command([runner.args.mpiexec,'-n',ranks,runner.args.executable,'-case',path,'-partition',partition],folder/'solve.log')
    require('status=success' in text,'Stokes solve did not report success')
    line=next(line for line in text.splitlines() if line.startswith('stokes2d '))
    diagnostic={key:float(value) for key,value in (word.split('=') for word in line.split()[1:])}
    data=read_output(folder/('solution.pvtu' if ranks>1 else 'solution.vtu'),n)
    errors=independent_errors(data,kind); representation=check_representation(data,basis)
    require(diagnostic['velocity_dofs']==2*(2*n+1)**2 and diagnostic['pressure_dofs']==(n+1)**2,
            'Production did not use distinct P2 velocity/P1 pressure dimensions')
    require(diagnostic['weak_divergence_residual']<2e-9,'Weak continuity equation did not converge')
    boundary_error=max(abs(value[a]-exact(kind,*data['points'][key][:2])[0][a])
                       for key,value in data['fields'].items() for a in range(2)
                       if min(abs(data['points'][key][0]),abs(data['points'][key][0]-1),
                              abs(data['points'][key][1]),abs(data['points'][key][1]-1))<1e-13)
    require(boundary_error<2e-9,'Nonzero physical velocity trace was not lifted correctly')
    direct_error=coefficient_error=None
    if kind=='patch':
        expected,coefficients=direct_reference(data,basis,kind)
        direct_error=max(abs(a-b) for key in expected for a,b in zip(expected[key],data['fields'][key]))
        coefficient_error=max(abs(a-b) for key in coefficients for a,b in zip(coefficients[key],data['coefficients'][key]))
        require(max(direct_error,coefficient_error)<2e-8,'Stokes differs from independent constrained dense saddle solve')
        require(max(errors[name] for name in ('velocity_l2','velocity_h1','pressure_l2','divergence_l2'))<2e-8,
                'Quadratic velocity/linear pressure exact patch failed')
    runner.record(label,n=n,ranks=ranks,basis=basis,kind=kind,explicit=explicit,independent_errors=errors,
                  representation=representation,diagnostics=diagnostic,boundary_max_abs=boundary_error,
                  direct_field_max_abs=direct_error,direct_coefficient_max_abs=coefficient_error,
                  duplicate_max_abs=data['duplicate_max_abs'])
    return data,errors


def check_small_flux(runner,basis,ranks):
    label=f'small-flux-{basis}-mpi{ranks}';folder=runner.work/label
    path=generate(folder,3,'tri','2.2',False,ranks==2);a=1e-12
    law=explicit_patch(basis);law['source']=[0.,0.]
    # Only the right edge has normal velocity. Its quadratic trace integrates
    # to zero, but neither the endpoints nor the hierarchical edge modes do.
    for bc in law['boundaries']:
        polynomial=([a/6,0.,-a,0.,0.,a] if bc['region']=='right' else [0.,a/6,0.,0.,0.,0.])
        bc['value']=[dict(polynomial=polynomial),0.]
    cfg=dict(mesh=str(folder/'mesh.msh'),output=str(folder/'balanced.vtu'),stokes2d=law,
             solver=dict(relative_tolerance=1e-10,absolute_tolerance=1e-24,maximum_iterations=1000))
    path.write_text(json.dumps(cfg,indent=2)+'\n')
    runner.command([runner.args.executable,'-case',path,'-prepare',folder/'part','-parts',ranks],folder/'prepare.log')
    command=[runner.args.mpiexec,'-n',ranks,runner.args.executable,'-partition',folder/'part','-case']
    text=runner.command(command+[path],folder/'balanced.log')
    require('status=success' in text,'Balanced small Stokes flux did not solve')
    data=read_output(folder/('balanced.pvtu' if ranks>1 else 'balanced.vtu'),3)
    error=max(abs(data['fields'][key][0]/a-(y*y-y+1/6)) for key,(x,y,_) in data['points'].items() if x==1.)
    require(error<1e-8,'Small physical Stokes trace was lost or changed')
    # u=(a*x,0) has uncompensated outward flux a even far below unit scale.
    for bc in law['boundaries']:
        bc['value']=[dict(polynomial=[0.,a,0.,0.,0.,0.]),0.]
    cfg['output']=str(folder/'failed.vtu');bad=folder/'incompatible.json'
    bad.write_text(json.dumps(cfg,indent=2)+'\n')
    for mode,extra in (('inspect',['-inspect']),('solve',[])):
        runner.command(command+[bad]+extra,folder/f'reject-{mode}.log','Incompatible Stokes velocity boundary flux')
    require(not (folder/'failed.vtu').exists() and not (folder/'failed.pvtu').exists(),
            'Pressure projection hid a small incompatible boundary flux')
    runner.record(label,ranks=ranks,basis=basis,trace_error_over_scale=error,rejected_net_flux=a)


def run(runner):
    peers={}; convergence={}
    for basis in ('nodal','hierarchical'):
        for ranks in (1,2):
            label=f'patch-{basis}-mpi{ranks}';peers[basis,ranks]=run_problem(runner,label,2,ranks,basis,'patch')[0]
            check_small_flux(runner,basis,ranks)
        run_problem(runner,f'explicit-patch-{basis}',3,2,basis,'patch',True)
        convergence[basis]=[run_problem(runner,f'mms-{basis}-n{n}',n,2,basis,'trigonometric')[1] for n in (4,8,16)]
    comparisons={}
    for label,left,right in (('mpi-nodal',peers['nodal',1],peers['nodal',2]),
                             ('mpi-hierarchical',peers['hierarchical',1],peers['hierarchical',2]),
                             ('basis-equivalence',peers['nodal',2],peers['hierarchical',2])):
        comparisons[label]=max(abs(a-b) for key in left['fields'] for a,b in zip(left['fields'][key],right['fields'][key]))
        require(comparisons[label]<2e-8,'MPI or basis changed the physical Stokes solution')
    rates={}
    for basis,rows in convergence.items():
        rates[basis]={name:[math.log(a[name]/b[name],2) for a,b in zip(rows,rows[1:])]
                      for name in ('velocity_l2','velocity_h1','pressure_l2')}
        for name,orders in rates[basis].items():
            require(min(orders)>(2.5 if name=='velocity_l2' else 1.6),'Stokes MMS refinement order is below the Taylor-Hood gate')
    spectra={str(n):inf_sup(fixture(n)) for n in (2,4,8)}
    hierarchical=inf_sup(fixture(2),'hierarchical');negative=inf_sup(fixture(4,1),require_stable=False)
    require(abs(hierarchical['beta']-spectra['2']['beta'])<2e-10,'Changing velocity representation changed inf-sup')
    require(min(v['beta'] for v in spectra.values())>.75*max(v['beta'] for v in spectra.values()),
            'Inf-sup deteriorated on the three fixture meshes')
    runner.evidence.update(comparisons=comparisons,convergence_orders=rates,inf_sup=spectra,
                           hierarchical_inf_sup=hierarchical,p1_p1_negative_control=negative)
    for label,topology,law,fragment in (('reject-quad','quad',dict(manufactured='patch'),'Tri3'),
        ('reject-modal','tri',dict(manufactured='patch',velocity_basis='modal'),'velocity_basis')):
        folder=runner.work/label;path=generate(folder,2,topology,'2.2')
        path.write_text(json.dumps(dict(mesh=str((folder/'mesh.msh').resolve()),output=str(folder/'failed.vtu'),stokes2d=law))+'\n')
        runner.command([runner.args.executable,'-case',path,'-prepare',folder/'part','-parts',1],folder/'reject.log',fragment)
        require(not (folder/'failed.vtu').exists(),'Rejected Stokes configuration published output')
    folder=runner.work/'reject-incompatible-flux';path=generate(folder,2,'tri','2.2',False,True)
    law=explicit_patch('hierarchical');law['source']=[1e16,-1e16]
    for boundary in law['boundaries']:
        boundary['value']=[dict(polynomial=[0.,1.,0.,0.,0.,0.]),0.]
    cfg=dict(mesh=str((folder/'mesh.msh').resolve()),output=str((folder/'failed.vtu').resolve()),stokes2d=law)
    path.write_text(json.dumps(cfg,indent=2)+'\n')
    runner.command([runner.args.executable,'-case',path,'-prepare',folder/'part','-parts',2],folder/'prepare.log')
    runner.command([runner.args.mpiexec,'-n',2,runner.args.executable,'-case',path,'-partition',folder/'part'],
                   folder/'reject.log','Incompatible Stokes velocity boundary flux')
    require(not (folder/'failed.pvtu').exists(),'Incompatible continuity published a pressure-projected solution')
    runner.evidence['expected_rejections']=['quad','modal','incompatible-flux-with-large-body-force','small-incompatible-flux']


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--executable','--exe',dest='executable',required=True)
    parser.add_argument('--mpiexec',required=True)
    parser.add_argument('--checks',choices=('all','edge-cases'),default='all')
    parser.add_argument('--layout-executable')
    args=parse_work_args(parser);selected=args.checks;args.checks='stokes2d' if selected=='all' else 'stokes2d-edge-cases'
    require(not args.work.exists() or not any(args.work.iterdir()),'Use a fresh work directory; preserve first failures')
    runner=Runner(args)
    try:
        if selected=='all': run(runner)
        else: run_edge_cases(runner)
        runner.evidence['status']='passed'
    except Exception as error:
        runner.evidence.update(status='failed',error=str(error),traceback=traceback.format_exc());raise
    finally: runner.store()
    print(json.dumps(dict(status='passed',cases=len(runner.evidence['results']),commands=len(runner.evidence['commands']))))


def run_edge_cases(runner):
    require(runner.args.layout_executable,'--layout-executable is required for the empty-field solve')
    folder=runner.work/'empty-local-pressure';folder.mkdir(parents=True)
    output=folder/'solution.vtu'
    text=runner.command([runner.args.mpiexec,'-n',2,runner.args.layout_executable,'-output',output],folder/'solve.log')
    require('pressure_owned_rank0=9 pressure_owned_rank1=0 velocity_nonempty_both=1' in text,
            'Native fixture did not exercise an empty local pressure block')
    data=read_output(folder/'solution.pvtu',2);expected,_=direct_reference(data,'hierarchical')
    gap=max(abs(a-b) for key in expected for a,b in zip(expected[key],data['fields'][key]))
    errors=independent_errors(data,'patch');representation=check_representation(data,'hierarchical')
    require(gap<2e-8 and max(errors[k] for k in ('velocity_l2','velocity_h1','pressure_l2','divergence_l2'))<2e-8,
            'Empty local pressure field changed the physical patch solution')
    runner.record('empty-local-pressure',ranks=2,pressure_owned=[9,0],direct_field_max_abs=gap,
                  independent_errors=errors,representation=representation)
    folder=runner.work/'reject-insufficient-velocity';path=generate(folder,1,'tri','2.2',False,True)
    cfg=dict(mesh=str((folder/'mesh.msh').resolve()),output=str((folder/'failed.vtu').resolve()),
             stokes2d=dict(manufactured='patch'))
    path.write_text(json.dumps(cfg,indent=2)+'\n')
    runner.command([runner.args.executable,'-case',path,'-prepare',folder/'part','-parts',2],folder/'prepare.log')
    runner.command([runner.args.mpiexec,'-n',2,runner.args.executable,'-case',path,'-partition',folder/'part'],
                   folder/'reject.log','insufficient free velocity DoFs')
    require(not (folder/'failed.pvtu').exists(),'Underdetermined pressure published output')
    runner.evidence['expected_rejections']=['insufficient-free-velocity-dimension']


if __name__=='__main__': main()
