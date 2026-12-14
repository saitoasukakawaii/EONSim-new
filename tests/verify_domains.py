"""Independent domains, unequal cell counts, shared kinematics/force balance and restart."""
import argparse,hashlib,json,math,re,subprocess,sys,xml.etree.ElementTree as ET
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'cases/fsi'))
from generate_domains import generate
p=argparse.ArgumentParser();p.add_argument('--executable',required=True);p.add_argument('--mpiexec',required=True);p.add_argument('--work',type=Path,required=True);p.add_argument('--scheme',choices=['be','bdf2','generalized_alpha'],default='be');a=p.parse_args();a.work.mkdir(parents=True,exist_ok=True)
import copy,shutil,struct,tempfile
def run_boundary(command, failure=None):
    result = subprocess.run(list(map(str, command)), text=True, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, timeout=90)
    if failure is None:
        if result.returncode or "status=success" not in result.stdout:
            raise RuntimeError(result.stdout)
    elif (not result.returncode or failure not in result.stdout or
          "fsi_step=" in result.stdout or "status=success" in result.stdout):
        raise RuntimeError(f"Expected pre-solve rejection {failure!r}\n{result.stdout}")
    return result.stdout


def verify_boundary_tags(args):
    root = Path(tempfile.mkdtemp(prefix="fsi-tags-", dir=args.work)).resolve()
    case = generate(root)
    base = json.loads(case.read_text())
    # A clamped x=1 interface gives u=0, p=constant. The force replay on
    # that interface must measure +p A, independent of the input load echo.
    base["fsi"].update(steps=1, pressure=1.75)
    base["fsi"]["domains"]["solid_constraints"].append(dict(tag=11, components=[0, 1, 2]))
    case.write_text(json.dumps(base))
    part = root / "part"
    run_boundary([args.executable, "-case", case, "-prepare", part, "-parts", 2])

    def check(label, cfg, failure=None, partition=part):
        path = root / (label + ".yaml")
        path.write_text(json.dumps(cfg))
        for mode in ("direct", "mpi"):
            command = [args.executable, "-case", path, "-output", root / f"{label}-{mode}.vtu"]
            if mode == "mpi":
                command = [args.mpiexec, "-n", 2, *command, "-partition", partition]
            log = run_boundary(command, failure)
            if failure is None:
                values = re.findall(r"^fsi_step=1\s.*?\bfluid_force=(\S+)", log, re.M)
                if len(values) != 1 or not math.isclose(float(values[0]), 1.75, rel_tol=0, abs_tol=2e-9):
                    raise AssertionError((mode, values, log))
                print(mode, "pressure reaction", values[0])
            else:
                print(mode, label, "rejected", failure)

    check("clamped", base)
    for key, tag in (("pressure_tags", 12), ("pressure_tags", 99),
                     ("fluid_constraints", 13), ("mesh_constraints", 14),
                     ("solid_constraints", 3)):
        cfg = copy.deepcopy(base)
        domains = cfg["fsi"]["domains"]
        if key == "pressure_tags":
            domains[key] = [tag]
            failure = "FSI pressure tag missing"
        else:
            domains[key][0]["tag"] = tag
            failure = "FSI constraint tag missing"
        check(f"{key}-{tag}", cfg, failure)

    # The valid pressure tag remains present on fluid faces. Relabel one
    # solid face as well, leaving the original prepared files untouched.
    mixed = root / "mixed"
    shutil.copytree(part, mixed)
    for rank in range(2):
        # Modify only the disposable copy. Verify the fixed-width, contiguous
        # HDF5 layout before addressing the dataset in the file.
        shard = mixed / f"rank_{rank}.h5"
        header = subprocess.check_output(["h5dump", "-pH", "-d", "/face_tags", shard], text=True)
        if "H5T_STD_I32LE" not in header or "CONTIGUOUS" not in header:
            raise AssertionError("unexpected face_tags storage")
        size = int(re.search(r"\bSIZE\s+(\d+)", header)[1])
        offset = int(re.search(r"\bOFFSET\s+(\d+)", header)[1])
        if not size:
            continue
        with shard.open("r+b") as stream:
            if not 0 < offset <= shard.stat().st_size-size:
                raise AssertionError("invalid face_tags offset")
            stream.seek(offset)
            tags = struct.unpack(f"<{size//4}i", stream.read(size))
            if 12 in tags:
                stream.seek(offset+4*tags.index(12))
                stream.write(struct.pack("<i", 1))
                break
    else:
        raise AssertionError("Missing solid cap")
    lines = (root / "solid.msh").read_text().splitlines()
    for index in range(lines.index("$Elements") + 2, lines.index("$EndElements")):
        row = lines[index].split()
        if row[1] == "2" and row[3] == "12":
            row[3] = "1"
            lines[index] = " ".join(row)
            break
    else:
        raise AssertionError("Missing Gmsh solid cap")
    (root / "mixed.msh").write_text("\n".join(lines) + "\n")
    cfg = copy.deepcopy(base)
    cfg["fsi"]["domains"]["solid_mesh"] = "mixed.msh"
    check("mixed", cfg, "Independent FSI boundary tags must be disjoint", mixed)


if a.scheme=='be': verify_boundary_tags(a)
case=generate(a.work)
if a.scheme!='be':
 cfg=json.loads(case.read_text());cfg['time']=dict(scheme=a.scheme);cfg['fsi']['stabilization_tau']=.05;case.write_text(json.dumps(cfg))
def run(args,error=None):
 r=subprocess.run([str(x) for x in args],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,timeout=80)
 if (r.returncode==0)!=(error is None) or (error and error not in r.stdout):raise RuntimeError(r.stdout)
 return r.stdout
def data(path,ranks,solid=False):
 result={};nodes=set();count=0
 for rank in range(ranks):
  suffix=('_solid' if solid else '')+(f'_rank{rank}' if ranks>1 else '')+'.vtu';root=ET.parse(path.with_name(path.stem+suffix))
  f={x.attrib['Name']:x.text.split() for x in root.findall('.//PointData/DataArray')};ids=list(map(int,f['mesh_node_id']));xyz=list(map(float,root.find('.//Points/DataArray').text.split()))
  connectivity=list(map(int,root.find('.//Cells/DataArray[@Name="connectivity"]').text.split()));count+=len(connectivity)//4
  nodes.update(ids[i] for i in connectivity)
  for i,n in enumerate(ids):
   if int(f['owner'][i])==rank:result[n]=xyz[3*i:3*i+3]+list(map(float,f['velocity'][3*i:3*i+3]))+list(map(float,f['displacement' if solid else 'mesh_displacement'][3*i:3*i+3]))
 return result,nodes,count
def pressure(path,ranks):
 result={}
 for rank in range(ranks):
  suffix=(f'_rank{rank}' if ranks>1 else '')+'.vtu';root=ET.parse(path.with_name(path.stem+suffix))
  f={x.attrib['Name']:x.text.split() for x in root.findall('.//PointData/DataArray')}
  for i,node in enumerate(f['mesh_node_id']):
   if int(f['owner'][i])==rank:result[int(node)]=float(f['pressure'][i])
 return result
def histories(path,ranks):
 result={}
 for solid in (False,True):
  for rank in range(ranks):
   suffix=('_solid' if solid else '')+(f'_rank{rank}' if ranks>1 else '')+'.vtu';root=ET.parse(path.with_name(path.stem+suffix))
   f={x.attrib['Name']:x.text.split() for x in root.findall('.//PointData/DataArray')}
   for name in f:
    if 'algorithmic_acceleration' not in name and name!='mesh_velocity':continue
    for i,node in enumerate(f['mesh_node_id']):
     if int(f['owner'][i])==rank:result[(solid,int(node),name)]=list(map(float,f[name][3*i:3*i+3]))
 return result
def compare(first,second,ranks):
 for solid in (False,True):
  x,_,_=data(first,ranks,solid);y,_,_=data(second,ranks,solid)
  assert max(abs(v-w) for n in x for v,w in zip(x[n],y[n]))<2e-9
 x,y=pressure(first,ranks),pressure(second,ranks);assert x.keys()==y.keys()
 assert max(abs(x[n]-y[n]) for n in x)<2e-9
 x,y=histories(first,ranks),histories(second,ranks);assert x.keys()==y.keys()
 assert max((abs(v-w) for n in x for v,w in zip(x[n],y[n])),default=0)<2e-9
solutions=[];pressures=[];all_histories=[]
for ranks in ((1,2,4) if a.scheme!='be' else (1,2)):
 part=a.work/f'part{ranks}';run([a.executable,'-case',case,'-prepare',part,'-parts',ranks])
 prefix=([a.mpiexec,'-n',ranks] if ranks>1 else [])+[a.executable,'-case',case,'-partition',part]
 out=a.work/f'full{ranks}.vtu';text=run(prefix+['-output',out]);f,fn,nf=data(out,ranks);s,sn,ns=data(out,ranks,True)
 assert nf!=ns and len(fn)!=len(sn)
 interface=fn&sn;assert len(interface)==9
 assert max(abs(v-w) for n in interface for v,w in zip(f[n],s[n]))<2e-10
 assert max(abs(float(x)) for x in re.findall('body_balance=(\\S+)',text))<2e-9
 assert max(abs(float(x)) for x in re.findall('power_balance=(\\S+)',text))<2e-9
 assert float(re.findall('position=(\\S+)',text)[-1])>0
 reports=[dict(item.split('=') for item in line.split()[1:]) for line in text.splitlines() if line.startswith('field_residual ')]
 assert len(reports)==20 and {f['name'] for f in reports}=={'velocity','pressure','mesh','structure'}
 for report in reports:
  assert report['accepted']=='1' and float(report['rms'])<=float(report['limit'])
  assert int(report['equation_rows'])>0 and int(report['constraint_rows'])==0
 solutions.append((f,s))
 pressures.append(pressure(out,ranks))
 all_histories.append(histories(out,ranks))
 if a.scheme=='generalized_alpha':
  history=all_histories[-1]
  assert max(abs(v-w) for n in interface for v,w in zip(history[(False,n,'mesh_velocity')],s[n][3:6]))<2e-10
 checkpoint=a.work/f'checkpoint{ranks}';run(prefix+['-checkpoint',checkpoint,'-stop_after',2,'-output',a.work/'partial.vtu'])
 snapshot={p:hashlib.sha256(p.read_bytes()).digest() for p in checkpoint.rglob('*') if p.is_file()}
 rejected=run(prefix+['-restart',checkpoint,'-checkpoint',checkpoint,'-snes_convergence_test','skip','-snes_max_it',0,
                      '-output',a.work/f'rejected{ranks}.vtu'],'Field acceptance failed')
 assert 'fsi_step=' not in rejected and 'status=success' not in rejected
 assert snapshot=={p:hashlib.sha256(p.read_bytes()).digest() for p in checkpoint.rglob('*') if p.is_file()}
 resumed=a.work/f'resumed{ranks}.vtu';run(prefix+['-restart',checkpoint,'-output',resumed]);compare(out,resumed,ranks)
 jacobian=run(prefix+['-snes_test_jacobian','-output',a.work/f'jac{ranks}.vtu'])
 (a.work/f'jacobian{ranks}.log').write_text(jacobian)
 errors=list(map(float,re.findall(r'\|\|J - Jfd\|\|_F/\|\|J\|\|_F\s*=\s*([^,\s]+)',jacobian)))
 # PETSc 默认单边差分的整体矩阵诊断；这不替代局部高精度方向导数或离散误差研究。
 assert len(errors)>=5 and all(math.isfinite(e) and 0<=e<1e-6 for e in errors),errors
 print('assembled Jacobian',ranks,'relative Frobenius error',max(errors))
 print('domains',ranks,'cells',nf,ns,'interface nodes',len(interface))
for parallel in solutions[1:]:
 for x,y in zip(solutions[0],parallel):assert max(abs(v-w) for n in x for v,w in zip(x[n],y[n]))<2e-9
for y in pressures[1:]:
 x=pressures[0];assert x.keys()==y.keys() and max(abs(x[n]-y[n]) for n in x)<2e-9
for y in all_histories[1:]:
 x=all_histories[0];assert x.keys()==y.keys()
 assert max((abs(v-w) for n in x for v,w in zip(x[n],y[n])),default=0)<2e-9
if a.scheme=='be':
 cfg=json.loads(case.read_text())
 domains=cfg['fsi']['domains']
 cap=next(bc for bc in domains['mesh_constraints'] if bc['tag']==3)
 cap['components'].append(0)
 cap_case=a.work/'mesh-cap.yaml'
 cap_case.write_text(json.dumps(cfg))
 prefix=[a.mpiexec,'-n',2,a.executable,'-case',cap_case,'-partition',a.work/'part2']
 run(prefix+['-output',a.work/'cap-conflict.vtu'],'Interface constraints conflict with free structure component')
 domains['mesh_interface_overrides_constraints']=True
 cap_case.write_text(json.dumps(cfg))
 cap_path=a.work/'cap-projected.vtu'
 run(prefix+['-output',cap_path])
 fluid,fn,_=data(cap_path,2);wall,sn,_=data(cap_path,2,True)
 cap_nodes={n for n in fn if abs(fluid[n][1]-fluid[n][7])<1e-12}
 rim=cap_nodes&sn
 assert rim and cap_nodes-rim
 assert max(abs(fluid[n][6]) for n in cap_nodes-rim)==0
 assert max(abs(wall[n][6]) for n in rim)>0
 assert max(abs(fluid[n][6]-wall[n][6]) for n in rim)<2e-10
# Field names and scales are input contracts; typos or incomplete declarations cannot fall back silently.
original_case=case.read_text()
for mode,error in (('scale','Invalid field tolerance or scale'),('missing','Missing solver field'),('unknown','Unknown solver field')):
 cfg=json.loads(original_case)
 if mode=='scale':cfg['solver']['fields']['mesh']['residual_scale']=0
 elif mode=='missing':del cfg['solver']['fields']['pressure']
 else:cfg['solver']['fields']['typo']=cfg['solver']['fields'].pop('pressure')
 case.write_text(json.dumps(cfg));run([a.executable,'-case',case],error)
case.write_text(original_case)
# A shifted solid must fail interface matching, not silently generate a mirrored solid.
solid=a.work/'solid.msh';original=solid.read_text();lines=original.splitlines()
for i in range(lines.index('$Nodes')+2,lines.index('$EndNodes')):
 row=lines[i].split();row[1]=str(float(row[1])+.01);lines[i]=' '.join(row)
solid.write_text('\n'.join(lines)+'\n');run([a.executable,'-case',case,'-prepare',a.work/'bad','-parts',2],'Unmatched');solid.write_text(original)
# Exercise the optional producer on a separate tiny conforming mesh. No
# physical qualification is inferred from this transport regression.
if a.scheme == 'generalized_alpha':
 import tempfile
 sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
 import csv, struct
 with tempfile.TemporaryDirectory(dir=a.work) as scratch:
  root = Path(scratch).resolve()
  deck = generate(root)
  cfg = json.loads(deck.read_text())
  cfg['time'] = dict(scheme='generalized_alpha', rho_infinity=.5)
  cfg['fsi'].update(svfsi_time_integration=True, material='nhk_m94',
                    mesh_elasticity_poisson=.3, stabilization_model='regular_tet')
  deck.write_text(json.dumps(cfg))
  run([a.executable, '-case', deck, '-prepare', root/'part', '-parts', 2])
  text = run([a.mpiexec, '-n', 2, a.executable, '-case', deck, '-partition', root/'part',
              '-output', root/'sample.vtu', '-stop_after', 1, '-solver_report',
              '-linear_evidence_prefix', root/'correction', '-fsi_weak_form_step', 1, '-linear_operator_step', 1])
  assert 'fsi_step=1 ' in text and not list(root.glob('*.partial'))
  # The locked Release CTest environment uses only the Python standard library.
  # Independently enumerate the owner shards and inspect all four PETSc headers.
  rows = int(re.search(r'solver_report ranks=2 dofs=(\d+)', text)[1])
  owned, roots, tags = set(), [], set()
  for rank in range(2):
   def read_shard(kind):
    name = f"correction.step-1.attempt-1.rank-{rank}.{kind}.csv"
    with (root/name).open(encoding="ascii", newline="") as stream:
     return list(csv.DictReader(stream))
   meta, = read_shard("meta")
   assert [int(meta[k]) for k in ("rank", "ranks", "step", "previous_step", "free_rows")] == [rank, 2, 1, 0, rows]
   nodes, cells, faces = (read_shard(k) for k in ("nodes", "cells", "faces"))
   assert [len(nodes), len(cells), len(faces)] == [int(meta[k]) for k in ("owned_nodes", "owned_cells", "owned_pressure_faces")]
   tags.update(int(v["tag"]) for v in faces)
   for node in nodes:
    assert node["node"] not in owned
    owned.add(node["node"])
    assert all(float(node[f"previous_{j}"]) == 0 for j in range(10))
    slots = [int(node[f"free_row_{j}"]) for j in range(10)]
    if int(node["interface"]):
     assert slots[:3] == slots[4:7] == slots[7:]
     slots = [slots[3], *slots[7:]]
    roots.extend(j for j in slots if j >= 0)
  assert tags == {1} and roots == list(range(rows))
  with (root/'correction.step-1.attempt-1.solve-1.petsc').open('rb') as stream:
   vectors=[]
   for _ in range(4):
    assert struct.unpack(">ii", stream.read(8)) == (1211214, rows)
    vectors.append(struct.unpack(f">{rows}d",stream.read(8*rows)))
   assert not stream.read(1)
  import math
  _,rhs,delta,action=vectors
  covered=0
  for rank in range(2):
   with (root/f'correction.step-1.attempt-1.solve-1.petsc.rank-{rank}.rows').open() as shard:
    version,n,first,last,alias=shard.readline().split()
    assert version=='EONSimRows1' and int(n)==rows and int(first)==covered and alias in ('0','1')
    covered=int(last)
    assert covered>=int(first)
    assert all(float(shard.readline())==0 for i in range(int(first),covered))
    for block in range(2-int(alias)):
     for i in range(int(first),covered):
      row,nz,*pairs=shard.readline().split()
      assert int(row)==i and len(pairs)==2*int(nz)
      indices=list(map(int,pairs[::2]))
      assert len(set(indices))==len(indices) and all(0<=j<rows for j in indices)
      values=list(map(float,pairs[1::2]))
      assert all(map(math.isfinite,values))
      if block==0:
       terms=[v*delta[j] for j,v in zip(indices,values)]
       assert abs(math.fsum(terms)-action[i])<=1e-13*math.fsum(map(abs,terms))+1e-28
    assert not shard.read()
  assert covered==rows
print('independent FSI domains passed')
