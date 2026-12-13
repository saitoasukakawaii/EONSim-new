"""Independent rotated-plane manufactured elliptic coordinate solve."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

exe,mpi=sys.argv[1:3]


def rotate(p):
    x,y,z=p
    return (.8*x+.6*z+2.,y-1.,-.6*x+.8*z+.3)


points={11:rotate((0.,0.,0.)),23:rotate((1.,0.,0.)),
        37:rotate((1.,1.,0.)),49:rotate((0.,1.,0.)),
        61:rotate((.16,.45,0.)),89:rotate((.5,.5,1.))}
target=dict(points)
target[61]=rotate((.5,.5,0.))
base=[(61,11,23),(61,23,37),(61,37,49),(61,49,11)]
sides=[(11,23,89),(23,37,89),(37,49,89),(49,11,89)]
cells=[(*f,89) for f in base]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def edge(x,t):
    return [tuple(x[b][i]-x[t[0]][i] for i in range(3)) for b in t[1:]]


def det(a):
    return dot(a[0],cross(a[1],a[2]))


def metric(t):
    # Manufacture a source conductivity by the pullback from the centered
    # target. Cartesian coordinates on the target satisfy the harmonic
    # equation, with zero tangent flux on the base and fixed side vertices.
    u,v=edge(points,t),edge(target,t)
    j=det(v)/det(u)
    assert j>0
    grads=[tuple(q/det(v) for q in cross(v[(k+1)%3],v[(k+2)%3])) for k in range(3)]
    inverse=[[sum(u[k][i]*grads[k][h] for k in range(3)) for h in range(3)] for i in range(3)]
    return [j*dot(inverse[i],inverse[h]) for i in range(3) for h in range(3)]


def source(path,*,nonplanar=False,mixed=False):
    nodes=[" ".join(map(str,(a,*p))) for a,p in points.items()]
    elements=[f"{i+1} 2 2 3 3 "+" ".join(map(str,t)) for i,t in enumerate(base)]
    elements += [f"{i+5} 2 2 {3 if nonplanar and i==0 else i+4} {i+4} "+
                 " ".join(map(str,t)) for i,t in enumerate(sides)]
    elements += [f"{i+20} 4 2 {20 if mixed and i>=2 else 10} 10 "+
                 " ".join(map(str,t)) for i,t in enumerate(cells)]
    path.write_text("\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes","6",
        *nodes,"$EndNodes","$Elements","12",*elements,"$EndElements",""]))


def run(root,src,name,*,ranks=1,tag=3,deck=None,failure=None,method="elliptic-tensor"):
    out=root/(name+".msh");report=root/(name+".json")
    cmd=[exe,"--input",str(src),"--output",str(out),"--report",str(report),
        "--method",method,"--slide-tag",str(tag),"--weight-power","0"]
    if deck is not None:
        cmd += ["--metric-file",str(deck)]
    if ranks>1:
        cmd=[mpi,"-n",str(ranks),*cmd,"--partition-dir",str(root/(name+"-parts"))]
    result=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
    if failure is not None:
        assert result.returncode!=0 and failure in result.stderr,result.stdout+result.stderr
        assert not out.exists() and not report.exists()
        return
    assert result.returncode==0,result.stdout+result.stderr
    lines=out.read_text().splitlines();i=lines.index("$Nodes");j=lines.index("$EndNodes")
    x={int(a[0]):tuple(map(float,a[1:])) for a in (s.split() for s in lines[i+2:j])}
    assert x.keys()==points.keys()
    r=json.loads(report.read_text())
    assert r["slide_tag"]==tag and r["sliding_nodes"]==1 and r["ranks"]==ranks,r
    assert all(x[a]==points[a] for a in points if a!=61)
    # The plane is rotated: explicitly check normal displacement and
    # compare the tangential coordinate against the analytic target.
    normal=(.6,0.,.8)
    assert abs(dot(tuple(x[61][i]-points[61][i] for i in range(3)),normal))<1e-12
    assert max(abs(x[61][i]-target[61][i]) for i in range(3))<2e-9,(x[61],target[61])
    assert r["accepted_steps"]==1 and r["status"]=="stationary_solution",r
    assert r["objective_after"]<r["objective_before"]
    assert r["after"]["minimum"]>r["before"]["minimum"]
    assert abs(r["after"]["volume"]-r["before"]["volume"])<1e-12
    assert abs(r["after"]["volume"]-1/3)<1e-12
    return x


with tempfile.TemporaryDirectory(prefix="mopt-planar-") as folder:
    root=Path(folder);src=root/"source.msh";source(src)
    deck=root/"metric.eonmetric"
    nodes=[" ".join(map(str,(a,*p))) for a,p in points.items()]
    rows=["EONMETRIC 1","nodes 6",*nodes,"cells 4"]
    rows += [" ".join(map(str,(i+20,10,*t,*metric(t)))) for i,t in enumerate(cells)]
    deck.write_text("\n".join([*rows,"end",""]))
    a=run(root,src,"serial",deck=deck)
    b=run(root,src,"distributed",ranks=2,deck=deck)
    assert max(abs(a[k][i]-b[k][i]) for k in points for i in range(3))<2e-9
    run(root,src,"feature-only",ranks=2,tag=4,failure="no eligible interior")
    run(root,src,"unknown",ranks=2,tag=99,failure="no exterior triangles")
    run(root,src,"wrong-method",method="laplace",failure="requires assembled elliptic-tensor")
    bad=root/"nonplanar-input.msh";source(bad,nonplanar=True)
    run(root,bad,"nonplanar",ranks=2,failure="not planar")
    bad=root/"mixed-input.msh";source(bad,mixed=True)
    run(root,bad,"material",ranks=2,failure="no eligible interior")
print("Rotated planar tangent PDE: manufactured coordinate, MPI identity and rejection passed")
