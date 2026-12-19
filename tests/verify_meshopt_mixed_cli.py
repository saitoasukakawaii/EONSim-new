"""Mixed native transport: independent fixture, exact ID/label and MPI check."""
import json
import math
import subprocess
import sys
import tempfile
from pathlib import Path

exe,mpi=sys.argv[1:3]
section=[(0.,0.),(1.,0.),(1.,1.),(0.,1.),(.5,.5)]
points=[(*p,float(k)) for k in range(3) for p in section]+[(.5,.5,3.)]
points[9]=(.35,.46,1.)
points[14]=(.42,.48,2.)
target=points.copy()
target[9]=(.5,.5,1.)
target[14]=(.5,.5,2.)
tri=[(0,1,4),(1,2,4),(2,3,4),(3,0,4)]
cells=[tuple(a+10 for a in t)+(15,) for t in tri]
cells += [tuple(a+5*k for a in t)+tuple(a+5*(k+1) for a in t)
          for k in (0,1) for t in tri]
node=lambda a:101+17*a
tet_faces=[(1,2,3),(0,3,2),(0,1,3),(0,2,1)]
prism_faces=[(0,2,1),(3,4,5),(0,1,4,3),(1,2,5,4),(2,0,3,5)]
faces={}
for c in cells:
    for f in tet_faces if len(c)==4 else prism_faces:
        face=tuple(c[a] for a in f)
        faces.setdefault(tuple(sorted(face)),[]).append(face)
assert all(len(v) in (1,2) for v in faces.values())
boundary=[v[0] for k,v in sorted(faces.items()) if len(v)==1]
nodes=[" ".join(map(str,(node(i),*p))) for i,p in enumerate(points)]
elems=[" ".join(map(str,(i+1,2 if len(f)==3 else 3,2,3,3,*map(node,f))))
       for i,f in enumerate(boundary)]
elems += [" ".join(map(str,(1000+i,4 if len(c)==4 else 6,2,10,10,*map(node,c))))
          for i,c in enumerate(cells)]


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def cross(a,b):
    return tuple(a[(i+1)%3]*b[(i+2)%3]-a[(i+2)%3]*b[(i+1)%3] for i in range(3))


def det(a):
    return dot(a[0],cross(a[1],a[2]))


def inv(a):
    d=det(a)
    assert d>0
    rows=[cross(a[(i+1)%3],a[(i+2)%3]) for i in range(3)]
    return [[rows[j][i]/d for j in range(3)] for i in range(3)]


def metric(c):
    # Independently construct source/target Jacobians at the reference center.
    if len(c)==4:
        d=[(-1,-1,-1),(1,0,0),(0,1,0),(0,0,1)]
    else:
        d=[(-.5,-.5,-1/3),(.5,0,-1/3),(0,.5,-1/3),
           (-.5,-.5,1/3),(.5,0,1/3),(0,.5,1/3)]
    def jac(x):
        return [[sum(x[a][i]*d[k][j] for k,a in enumerate(c))
                 for j in range(3)] for i in range(3)]
    j=jac(points);ti=inv(jac(target))
    a=[[sum(j[i][k]*ti[k][h] for k in range(3)) for h in range(3)] for i in range(3)]
    return [dot(a[i],a[h])/det(a) for i in range(3) for h in range(3)]


def read(path):
    rows=path.read_text().splitlines()
    a,b=rows.index("$Nodes"),rows.index("$EndNodes")
    xyz={int(v[0]):tuple(map(float,v[1:])) for v in (l.split() for l in rows[a+2:b])}
    a,b=rows.index("$Elements"),rows.index("$EndElements")
    records={}
    for l in rows[a+2:b]:
        x=list(map(int,l.split()))
        records[x[0]]=(x[1],x[3],tuple(sorted(x[3+x[2]:])))
    return xyz,records


with tempfile.TemporaryDirectory(prefix="mixed-cli-") as folder:
    root=Path(folder);src=root/"source.msh"
    src.write_text("\n".join(["$MeshFormat","2.2 0 8","$EndMeshFormat","$Nodes",str(len(nodes)),
        *nodes,"$EndNodes","$Elements",str(len(elems)),*elems,"$EndElements",""]))
    deck=root/"metric.eonmetric"
    rows=["EONMETRIC 2","nodes "+str(len(nodes)),*nodes,"cells "+str(len(cells))]
    rows += [" ".join(map(str,(1000+i,10,len(c),*map(node,c),*metric(c)))) for i,c in enumerate(cells)]
    rows+=["end"]
    deck.write_text("\n".join(rows)+"\n")
    initial,records=read(src)

    def run(name,ranks=1,metric_file=deck,extra=(),failure=None):
        out=root/name
        cmd=[exe,"--input",str(src),"--output",str(out),"--weight-power","0"]
        if metric_file is not None:
            cmd+=["--metric-file",str(metric_file)]
        if ranks>1:
            cmd=[mpi,"-n",str(ranks),*cmd,"--partition-dir",str(root/(name+"-parts"))]
        r=subprocess.run([*cmd,*extra],capture_output=True,text=True,timeout=100)
        if failure is not None:
            assert r.returncode!=0 and failure in r.stderr,r.stdout+r.stderr
            assert not out.exists()
            return
        assert r.returncode==0,r.stdout+r.stderr
        coords,actual=read(out/"optimized.msh")
        assert actual==records and coords.keys()==initial.keys()
        report=json.loads((out/"report.json").read_text())
        assert report["ranks"]==ranks and report["nodes"]==16 and report["cells"]==12
        assert report["metric_cells"]==(12 if metric_file else 0)
        return coords,report

    a,r=run("serial")
    b,s=run("distributed",2)
    expect={node(9):(.46811196478037387,.49129337829271247,1.),
            node(14):(.5137677345285628,.503865353599096,2.)}
    for i,p in initial.items():
        if i not in expect:
            assert a[i]==b[i]==p
        else:
            assert max(abs(x-y) for x,y in zip(a[i],expect[i]))<2e-9,(a[i],expect[i])
            assert max(abs(x-y) for x,y in zip(a[i],b[i]))<2e-9
    for report in (r,s):
        assert report["status"]=="stationary_solution" and report["step_fraction"]==1,report
        assert report["energy_after"]<report["energy_before"]
        assert sum(q["cells"] for q in report["after"])==12
        assert abs(sum(q["volume"] for q in report["after"])-7/3)<1e-11
        assert all(q["minimum"]>p["minimum"] for p,q in zip(report["before"],report["after"]))
    rest,rr=run("identity",metric_file=None)
    assert rest==initial and rr["status"]=="stationary"
    bad=root/"bad.eonmetric"
    for name,index,slot,value,message in (
        ("version",0,1,"1","version"),
        ("coordinate",2,1,"99","coordinate"),
        ("width",len(nodes)+3,2,"5","width"),
        ("material",len(nodes)+3,1,"99","physical tag"),
        ("spd",len(nodes)+3,7,"-1","SPD"),
    ):
        data=rows.copy();row=data[index].split();row[slot]=value;data[index]=" ".join(row)
        bad.write_text("\n".join(data)+"\n")
        run("reject-"+name,2,metric_file=bad,failure=message)
    run("reject-quality",2,extra=("--min-tet-ratio","1"),failure="floor")
print("Mixed Tet4/Prism6 CLI serial and MPI metric identity, geometry and failure publication passed")
