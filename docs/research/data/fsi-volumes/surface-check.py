import sys, os, math, json, hashlib
from pathlib import Path
sys.path.insert(0,'benchmarks/solvers')
from benchmark_fsi_volumes import check,generate,digest,source_id,prepare,write,read
from study_fsi_volume_wall import collect, compare, execute
from types import SimpleNamespace
f=Path("build/fsi-vol/cylinder")
side,axial=map(int,sys.argv[1:])
m=read(f/'main/results.json')
meta=m['metadata']
exe=f/'candidate'
assert source_id()==meta['source_sha256'] and digest(exe)==meta['executables_sha256']['candidate']
assert meta['generator_sha256']==digest(Path('cases/fsi/generate_mixed_tube.py'))
assert all(digest(Path(p))==v for p,v in meta['files_sha256'].items())
os.environ.update(meta['environment'])
ranks=meta['ranks']
steps=meta['steps']
out=f/f'surface-{side}-{axial}'
out.mkdir(exist_ok=True,parents=True)
doc=dict(metadata=dict(ranks=ranks,steps=steps,parent_sha256=digest(f/'main/results.json'),exe_sha256=digest(exe),
            side=side,axial=axial,driver_sha256=digest(Path(__file__))),case=m['case'],meshes={},runs={},order=[])
sizes=(side,9,2,2,axial)
samples={}
for walltype in ['tet','prism']:
    base=out/'inputs'/walltype
    folder=base/'tet-prism'
    parts=folder/f"parts{ranks}"
    assert not parts.exists()
    path=generate(folder,"tet-prism",*sizes,steps=steps,tet_wall=walltype=='tet')
    flow=digest(folder/'fluid.msh')
    assert doc['metadata'].setdefault('fluid_sha256',flow)==flow
    execute([exe, "-case", path, "-prepare", parts, "-parts", ranks],folder/'prep.log')
    params=SimpleNamespace(inputs=base,ranks=ranks,steps=steps,reuse_inputs=True,mapped_high_order=False)
    grid,case=prepare(params,'tet-prism',sizes)
    assert case==m['case']
    print("start",walltype,grid['cells'],flush=True)
    work=out/'run-1'/walltype
    work.mkdir(parents=True)
    execute([*meta['launch'],exe,'-case',path,'-partition',parts,*meta['options'],'-output',work/'tube.vtu','-stop_after',steps],work/'solver.log')
    result=check(work,steps,ranks,grid,.002,meta['backend'])
    result.update(log_sha256=digest(work/'solver.log'),history_sha256=digest(work/'tube.csv'))
    doc['runs'][walltype]=[result]
    doc['meshes'][walltype]=grid
    doc['order'].append([1,walltype])
    write(out/'results.json',doc)
    samples[walltype]=collect(work,grid)
    print('done',walltype,result['dofs'],sum(result['iterations']),flush=True)
doc['comparisons']={'wall_only_2':compare(samples['tet'],samples['prism'])}
print(doc['comparisons'],flush=True)
write(out/'results.json',doc)
