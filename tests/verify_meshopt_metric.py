"""Independent nonuniform cell-metric graph oracle and collective input rejection."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

exe=Path(sys.argv[1]).resolve()
mpi=sys.argv[2]
p={11:(0.,0.,0.),19:(1.,0.,0.),23:(.5,math.sqrt(3)/2,0.),
   47:(.5,math.sqrt(3)/6,math.sqrt(2/3)),101:(.42,.06,.04)}
faces=[(11,19,23),(11,19,47),(11,23,47),(19,23,47)]
tets=[(11,19,23,101),(19,11,47,101),(11,23,47,101),(23,19,47,101)]
metric=[(1+.04*i,.01,0,.01,1+.02*i,0,0,0,1.) for i in range(4)]

def invoke(root,src,deck,name,ranks=1,fail=False,method="metric-graph"):
    out,report=root/(name+".msh"),root/(name+".json")
    cmd=[str(exe),"--input",str(src),"--output",str(out),"--report",str(report),
         "--method",method,"--iterations","1" if method=="metric-graph" else "15",
         "--weight-power","0","--metric-file",str(deck)]
    if ranks>1:cmd=[mpi,"-n",str(ranks),*cmd,"--partition-dir",str(root/(name+"-part"))]
    r=subprocess.run(cmd,capture_output=True,text=True,timeout=90)
    if fail:
        assert r.returncode and not out.exists() and not report.exists(),r.stdout+r.stderr
        return
    assert not r.returncode,r.stdout+r.stderr
    a=json.loads(report.read_text())
    assert a["metric_cells"]==4 and a["ranks"]==ranks
    rows=out.read_text().splitlines();i=rows.index("$Nodes");j=rows.index("$EndNodes")
    coords={int(v[0]):tuple(map(float,v[1:])) for v in (s.split() for s in rows[i+2:j])}
    assert all(coords[i]==p[i] for i in (11,19,23,47))
    return coords,a

with tempfile.TemporaryDirectory() as tmp:
    root=Path(tmp);src=root/"in.msh";deck=root/"metric.eonmetric"
    nodes=[str(i)+" "+" ".join(map(str,x)) for i,x in p.items()]
    elements=[f"{i+1} 2 2 3 3 "+" ".join(map(str,t)) for i,t in enumerate(faces)]
    elements += [f"{i+10} 4 2 10 10 "+" ".join(map(str,t)) for i,t in enumerate(tets)]
    src.write_text("\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes","5",*nodes,
                            "$EndNodes","$Elements","8",*elements,"$EndElements",""]))
    rows=["EONMETRIC 1","nodes 5",*nodes,"cells 4"]
    # Deliberately reverse record order; stable cell IDs, not position, map tensors.
    rows += [" ".join(map(str,(i+10,10,*tets[i],*metric[i]))) for i in reversed(range(4))]
    rows += ["end"]
    deck.write_text("\n".join(rows)+"\n")
    # Graph solve with one free node: weighted centroid from independently
    # reconstructed directional edge coefficients, not the solver's stiffness.
    weights={}
    for t,M in zip(tets,metric):
        for a in t[:3]:
            d=[p[a][i]-p[101][i] for i in range(3)]
            w=sum(d[i]*M[3*i+j]*d[j] for i in range(3) for j in range(3))/sum(v*v for v in d)
            weights[a]=weights.get(a,0)+w
    expected=tuple(sum(w*p[a][i] for a,w in weights.items())/sum(weights.values()) for i in range(3))
    a,ra=invoke(root,src,deck,"serial")
    b,rb=invoke(root,src,deck,"parallel",2)
    assert ra["accepted_steps"]==rb["accepted_steps"]==1
    assert max(abs(a[101][i]-expected[i]) for i in range(3))<1e-9
    assert max(abs(a[k][i]-b[k][i]) for k in p for i in range(3))<1e-9
    a,ra=invoke(root,src,deck,"flow",method="mmpde")
    b,rb=invoke(root,src,deck,"flow-mpi",2,method="mmpde")
    assert ra["objective_after"]<ra["objective_before"]
    assert max(abs(a[k][i]-b[k][i]) for k in p for i in range(3))<1e-9
    bad=root/"bad.eonmetric"
    for label,idx,slot,value in (("coordinate",2,1,"5"),("cell",8,0,"999"),
                                 ("vertex",8,2,"999"),("spd",8,6,"-1")):
        corrupt=rows.copy();v=corrupt[idx].split();v[slot]=value;corrupt[idx]=" ".join(v)
        bad.write_text("\n".join(corrupt)+"\n")
        invoke(root,src,bad,"reject-"+label,2,fail=True)
print("EONMETRIC independent nonuniform graph, MPI identity and rejection passed")
