# Recorded from the already executed inline Python body; this pathname was not
# itself executed. Requires PYTHONPATH=tests and the locked runtime environment.
import argparse, copy, json, shutil, traceback
from pathlib import Path
import xml.etree.ElementTree as ET
from verify_scalar_materials import Runner, require, field_difference, digest, snapshot
from verify_scalar_cubic_data import dense_system, quadratic_scalar
from verify_scalar_capacity import solve_dense
folder=Path('build/fem-gen-10/cubic-example').resolve(); folder.mkdir(parents=True,exist_ok=True)
args=argparse.Namespace(executable=str(Path('build/release/eonsim').resolve()),mpiexec='/workspace/scratch/0d5888815205/eonsim-deps/petsc-3.23.7/bin/mpiexec',work=folder,checks='cubic-data-real-mixed-example')
r=Runner(args)
try:
 for name in ('cubic_data.yaml','layered_capacity.msh'): shutil.copyfile(Path('cases/scalar2d')/name,folder/name)
 case=folder/'cubic_data.yaml'; part=folder/'part'
 r.command([args.executable,'-case',case,'-prepare',part,'-parts',2],folder/'prepare.log')
 log=r.command([args.mpiexec,'-n',2,args.executable,'-case',case,'-partition',part],folder/'run.log')
 pvtu=folder/'cubic_data.pvtu'; pieces=ET.parse(pvtu).findall('.//Piece')
 data=dict(fields={},points={},cells=[]); copies=[]
 for rank,source in enumerate(pieces):
  root=ET.parse(folder/source.attrib['Source']); piece=root.find('.//Piece'); n=int(piece.attrib['NumberOfPoints'])
  arrays={a.attrib['Name']:(a.text or '').split() for a in piece.findall('./PointData/DataArray')}
  ids=list(map(int,arrays['mesh_node_id'])); owners=list(map(int,arrays['owner'])); values=list(map(float,arrays['u']))
  raw=list(map(float,piece.find('./Points/DataArray').text.split())); points=[tuple(raw[3*i:3*i+3]) for i in range(n)]
  for i in range(n):
   key=(ids[i],);copies.append((key,values[i]))
   if owners[i]==rank:
    require(key not in data['fields'],'Repeated owned vertex');data['fields'][key]=(values[i],);data['points'][key]=points[i]
  ca={a.attrib['Name']:list(map(int,(a.text or '').split())) for a in piece.findall('./Cells/DataArray')}; start=0
  for end,kind in zip(ca['offsets'],ca['types']):
   indices=ca['connectivity'][start:end];start=end
   data['cells'].append(dict(kind=kind,points=[points[i] for i in indices],values=[values[i] for i in indices],identity=tuple(sorted((ids[i],) for i in indices)),rank=rank))
 require(len(data['fields'])==25 and len(data['cells'])==24,'Example mesh size changed')
 require(sorted({c['kind'] for c in data['cells']})==[5,9],'Example lacks either Tri3 or Quad4')
 require(all(abs(v-data['fields'][k][0])<2e-9 for k,v in copies),'Example ghost copies disagree')
 scalar=quadratic_scalar(degree=1);scalar['capacity']=1.
 problem=dict(offset=(0.,0.),cfg=dict(scalar2d=scalar))
 system=dense_system(problem,data);expected=solve_dense(system['operator'],system['load'](0.)[0],system['essential'](0.))
 comparison=field_difference({k:(v,) for k,v in zip(system['keys'],expected)},data['fields'],2e-9)
 actual=[data['fields'][k][0] for k in system['keys']];integral=sum(w*u for w,u in zip(system['unit'],actual));boundary=system['boundary_integrals'](actual,0.)
 history=next(line for line in log.splitlines() if line.startswith('scalar_step='));history={k:float(v) for k,v in (x.split('=',1) for x in history.split())}
 require(abs(history['integral']-integral)<2e-9,'Example integral log differs from actual output')
 r.record('real-cubic-data-yaml',ranks=2,cells=24,triangles=sum(c['kind']==5 for c in data['cells']),quadrilaterals=sum(c['kind']==9 for c in data['cells']),vertices=25,input_sha256=digest(case),mesh_sha256=digest(folder/'layered_capacity.msh'),independent_dense_comparison=comparison,integral=integral,continuum_integral=3.75,integral_discretization_difference=abs(integral-3.75),boundary_integrals=boundary,output_hashes={p.name:digest(p) for p in folder.glob('cubic_data*.vt*')})
 r.evidence['status']='passed'
except Exception as e:
 r.evidence.update(status='failed',error=str(e),traceback=traceback.format_exc());raise
finally:r.store()
print(json.dumps(r.evidence['results'][-1],indent=2))
