import sys,math
from pathlib import Path
sys.path.insert(0,'benchmarks/solvers')
from benchmark_fsi_volumes import read, write, digest, check
from compare_fsi_aligned_nodes import nodes
f=Path('build/fsi-vol/cylinder')
out={}
def report(ref,other,axial,sectors):
    a=nodes(ref,'solid')
    b=nodes(other,'solid')
    def squared(x):return sum(t*t for t in x)
    def radial(v,y,z):return y*v[1]+z*v[2]
    assert a.keys()==b.keys()
    rows=[[] for _ in range(axial+1)]
    for k,entry in a.items():
        x,y,z=entry[1]
        if abs(math.hypot(y,z)-1)>1.e-9:continue
        ix=round(x*axial/6)
        assert abs(x-ix*6/axial)<1.e-12 and math.dist(entry[1],b[k][1])<1.e-12
        r=entry[2]['displacement']
        v=b[k][2]['displacement']
        diff=[u-w for u,w in zip(r,v)]
        rows[ix].append((squared(diff),squared(r),radial(diff,y,z)**2,radial(r,y,z)**2))
    assert all(len(q)==sectors for q in rows)
    se=[math.fsum(z[0] for z in q) for q in rows]
    sums=[math.fsum(z[j] for q in rows for z in q) for j in range(4)]
    total=math.fsum(se)
    return dict(axial=axial,sectors=sectors,nodes=sum(len(q) for q in rows),dx=6/axial,
                relative_l2=math.sqrt(total/sums[1]),radial_relative_l2=math.sqrt(sums[2]/sums[3]),
                radial_share=sums[2]/sums[0],first_ring_share=se[1]/total,
                first_0p3_share=math.fsum(se[:1+axial//20])/total,
                ring_share=[v/total for v in se])
for n in (2,4,8):
    a=f/'wall/run-1'/f'tet-wall-{n}'
    b=f/('main/run-1/aligned-tet-prism' if n==2 else 'wall/run-1/prism-wall-'+str(n))
    v=report(a,b,80,32)
    assert abs(v['relative_l2']-read(f/'wall/results.json')['comparisons'][f'wall_only_{n}']['interface_displacement']['relative_l2'])<1.e-13
    out[f"wall-{n}"]=v
for d in sorted(f.glob('surface-*-*')):
    if not d.is_dir(): continue
    data=read(d/'results.json')
    assert data['metadata']['parent_sha256']==digest(f/'main/results.json')
    for wall in ('tet','prism'):
        k=d/'run-1'/wall
        r=data['runs'][wall][0]
        assert digest(k/'tube.csv')==r['history_sha256'] and digest(k/'solver.log')==r['log_sha256']
        assert digest(d/'inputs'/wall/'tet-prism/fluid.msh')==data['metadata']['fluid_sha256']
        assert check(k,4,8,data['meshes'][wall],.002,'m5')=={key:val for key,val in r.items() if not key.endswith('_sha256')}
    v=report(d/'run-1/tet',d/'run-1/prism',data['metadata']['axial'],4*data['metadata']['side'])
    assert abs(v['relative_l2']-data['comparisons']['wall_only_2']['interface_displacement']['relative_l2'])<1.e-13
    out[d.name]=v
write(f/'interface.json',out)
for k,r in out.items():
    print(k,*(f"{x}={r[x]:.5g}" for x in ("relative_l2","radial_relative_l2","first_ring_share","first_0p3_share")))
