"""MOPT-28: manufactured coordinate map with full off-diagonal SPD tensors."""
import math
import json
import subprocess
import tempfile
import sys
from pathlib import Path

exe, mpi = sys.argv[1:3]
p={11:(0.,0.,0.),19:(1.,0.,0.),23:(.5,math.sqrt(3)/2,0.),
   47:(.5,math.sqrt(3)/6,math.sqrt(2/3)),101:(.42,.06,.04)}
target=dict(p, **{})
target[101]=tuple(sum(p[a][i] for a in (11,19,23,47))/4 for i in range(3))
faces=[(11,19,23),(11,19,47),(11,23,47),(19,23,47)]
cells=[(11,19,23,101),(19,11,47,101),(11,23,47,101),(23,19,47,101)]


def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))
def edges(x,t): return [tuple(x[b][i]-x[t[0]][i] for i in range(3)) for b in t[1:]]
def determinant(a): return dot(a[0],cross(a[1],a[2]))


def metric(t):
    # Pullback of identity conductivity on a regular centered target:
    # D = det(F) F^-1 F^-T, F maps source to target.
    u,v=edges(p,t),edges(target,t)
    j=determinant(v)/determinant(u)
    grads=[tuple(q/determinant(v) for q in cross(v[(k+1)%3],v[(k+2)%3])) for k in range(3)]
    inverse=[[sum(u[k][i]*grads[k][h] for k in range(3)) for h in range(3)] for i in range(3)]
    return [j*dot(inverse[i],inverse[h]) for i in range(3) for h in range(3)]


with tempfile.TemporaryDirectory() as d:
    root=Path(d); source=root/"source.msh"; deck=root/"metric.eonmetric"
    nodes=[" ".join(map(str,(a,*x))) for a,x in p.items()]
    elems=[f"{i+1} 2 2 3 3 "+" ".join(map(str,t)) for i,t in enumerate(faces)]
    elems += [f"{i+10} 4 2 10 10 "+" ".join(map(str,t)) for i,t in enumerate(cells)]
    source.write_text("\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes","5",*nodes,
        "$EndNodes","$Elements","8",*elems,"$EndElements",""]))
    rows=["EONMETRIC 1","nodes 5",*nodes,"cells 4"]
    rows += [" ".join(map(str,(i+10,10,*t,*metric(t)))) for i,t in enumerate(cells)]
    deck.write_text("\n".join([*rows,"end",""]))
    for ranks in (1,2):
        out=root/f"out{ranks}.msh"; report=root/f"out{ranks}.json"
        cmd=[exe,"--input",str(source),"--output",str(out),"--report",str(report),
             "--method","elliptic-tensor","--iterations","3","--weight-power","0","--metric-file",str(deck)]
        if ranks==2: cmd=[mpi,"-n","2",*cmd,"--partition-dir",str(root/"parts")]
        proc=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
        assert proc.returncode==0,proc.stdout+proc.stderr
        lines=out.read_text().splitlines();i=lines.index("$Nodes");j=lines.index("$EndNodes")
        x={int(r[0]):tuple(map(float,r[1:])) for r in (s.split() for s in lines[i+2:j])}
        assert all(x[a]==p[a] for a in (11,19,23,47))
        assert max(abs(x[101][i]-target[101][i]) for i in range(3))<1e-9,(x,target)
        r=json.loads(report.read_text())
        assert r["metric_cells"]==4 and r["ranks"]==ranks
        assert r["objective_after"]<r["objective_before"]
        assert r["after"]["minimum"]>r["before"]["minimum"]
        assert r["accepted_steps"]==1 and r["status"]=="stationary",r
print("MOPT-28 manufactured SPD coordinate diffusion: 1/2 ranks passed")
