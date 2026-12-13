"""Independent geometry/identity oracle for the meshopt CLI; no production kernels."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

def sub(a,b): return tuple(x-y for x,y in zip(a,b))
def dot(a,b): return sum(x*y for x,y in zip(a,b))
def cross(a,b): return (a[1]*b[2]-a[2]*b[1],a[2]*b[0]-a[0]*b[2],a[0]*b[1]-a[1]*b[0])
def vol(p,t):
    a,b,c,d=(p[i] for i in t)
    return dot(sub(b,a),cross(sub(c,a),sub(d,a)))/6
def ratio(p,t):
    v=vol(p,t)
    assert v>0
    return 12*(3*v)**(2/3)/sum(dot(sub(p[i],p[j]),sub(p[i],p[j])) for k,i in enumerate(t) for j in t[k+1:])
def write(path):
    p={11:(0.,0.,0.),19:(1.,0.,0.),23:(.5,math.sqrt(3)/2,0.),
       47:(.5,math.sqrt(3)/6,math.sqrt(2/3)),101:(.42,.06,.04)}
    faces=[(11,19,23),(11,19,47),(11,23,47),(19,23,47)]
    tets=[]
    for f in faces:
        t=(*f,101)
        if vol(p,t)<0:t=(f[1],f[0],f[2],101)
        tets.append(t)
    lines=["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes",str(len(p))]
    lines += [f"{i} {' '.join(map(str,v))}" for i,v in p.items()]
    lines += ["$EndNodes","$Elements","8"]
    lines += [f"{i+1} 2 2 3 3 {' '.join(map(str,t))}" for i,t in enumerate(faces)]
    lines += [f"{i+10} 4 2 10 10 {' '.join(map(str,t))}" for i,t in enumerate(tets)]
    path.write_text("\n".join(lines+["$EndElements",""]))
    return p,tets
def read(path):
    lines=path.read_text().splitlines();i=lines.index("$Nodes");j=lines.index("$EndNodes")
    p={int(row[0]):tuple(map(float,row[1:])) for row in (x.split() for x in lines[i+2:j])}
    i=lines.index("$Elements");j=lines.index("$EndElements")
    return p,{int(x.split()[0]):x for x in lines[i+2:j]}
exe=Path(sys.argv[1]).resolve()
with tempfile.TemporaryDirectory() as folder:
    root=Path(folder);src=root/"in.msh";p,tets=write(src);_,cells=read(src)
    for method in ("laplace","weighted-laplace","metric-graph","mmpde"):
        out=root/(method+".msh");report=root/(method+".json")
        run=subprocess.run([str(exe),"--input",str(src),"--output",str(out),"--report",str(report),
                            "--method",method,"--iterations","20"],capture_output=True,text=True,timeout=60)
        assert run.returncode==0,run.stdout+run.stderr
        y,new_cells=read(out);a=json.loads(report.read_text())
        assert p.keys()==y.keys() and cells==new_cells
        assert all(y[i]==p[i] for i in (11,19,23,47))
        q0=min(ratio(p,t) for t in tets);q1=min(ratio(y,t) for t in tets)
        assert q1>=q0-1e-12
        assert abs(q1-a["after"]["minimum"])<1e-12
        if method=="laplace":
            assert q1>q0+.05 and a["accepted_steps"]>0
    if len(sys.argv)>2:
        for method in ("laplace","mmpde"):
            out=root/(method+"-mpi.msh");report=root/(method+"-mpi.json")
            run=subprocess.run([sys.argv[2],"-n","2",str(exe),"--input",str(src),"--output",str(out),
                                "--report",str(report),"--partition-dir",str(root/(method+"-parts")),
                                "--method",method,"--iterations","20"],capture_output=True,text=True,timeout=90)
            assert run.returncode==0,run.stdout+run.stderr
            y,new_cells=read(out);serial,_=read(root/(method+".msh"));a=json.loads(report.read_text())
            assert a["ranks"]==2 and y.keys()==serial.keys() and cells==new_cells
            assert all(y[i]==p[i] for i in (11,19,23,47))
            assert max(abs(v-w) for i in y for v,w in zip(y[i],serial[i]))<1e-9
    bad=root/"bad.msh";rep=root/"bad.json"
    run=subprocess.run([str(exe),"--input",str(src),"--output",str(bad),"--report",str(rep),
                        "--min-ratio","1"],capture_output=True,timeout=60)
    assert run.returncode!=0 and not bad.exists() and not rep.exists()
print("Independent meshopt geometry and rejection checks passed")
