"""Read-only job 734 audit. Run with the archived stage env.sh and Python -B."""
import collections
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import numpy as np

stage = Path("/home/shuoxing/workspace/fsi-scalable-10-runs/temporal-A.5MewJgeT")
root = stage/"temporal-734"
sys.path.insert(0,str(stage))
import temporal as t
from tube_protocol import budget, compare_face_history
from paired_tube import compare
def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    return json.loads(p.read_bytes())
def close(a,b):
    if not math.isclose(a,b,rel_tol=2e-9,abs_tol=2e-21):
        raise ValueError((a,b))
def rows(p):
    with p.open() as f:
        return [{k:float(v) for k,v in r.items()} for r in csv.DictReader(f)]
def group(a,b):
    if a.keys()!=b.keys(): raise ValueError("node coverage")
    g=collections.defaultdict(list)
    for k,v in a.items():
        g[("solid" if k[0] else "fluid")+"/"+k[2]].append(math.dist(v,b[k]))
    assert len(g)==11
    return {k:(sum(x*x for x in v)/len(v),max(v)) for k,v in g.items()}

summary=read(root/"temporal-summary.json")
assert digest(root/"temporal-summary.json")=="4efdf0d5521e64883c288da117e889c0fa5dbce6a21108963a936336bbe70d9e"
assert (root/"exit-code.txt").read_text().strip()=="0" and not summary["errors"]
report=dict(job=734,summary_sha256=digest(root/"temporal-summary.json"),arms={},same_dt={},temporal={},hotspots={},rcr_dt={})
ns=(32,64,128)
methods=("candidate","direct")
meta,meshpart,meshes=t.setup()
fluid,solid=meshes
faces=collections.defaultdict(set)
for tag,tri in fluid[2]:
    for node in tri: faces[node].add(tag)
coords={tuple(round(c,11) for c in xyz):node for node,xyz in fluid[0].items()}
ifnodes={node for tag,tri in solid[2] if tag==13 for node in tri}
spec=read(t.DATA/"fsi-scalable-05/output-fields-v2.1.json")
omega=2*math.pi/spec["period_seconds"]
histories={}
phys={}
for n in ns:
    folder=root/f"dt-{n}"
    receipt=read(folder/"physical-comparison.json")
    for m in methods:
        path=folder/m
        run=read(path/"run.json")
        assert run["exit_code"]==0 and not run["guard_error"] and run["log_sha256"]==digest(path/"solve.log")
        assert sorted(run["bindings"].values())==[[0],[1],[2],[3]]
        audit=t.audit_corrections(path,7*n,4,t.LU if m=="direct" else t.FIXED)
        manifest=t.output_manifest(path,7*n,4,dt=1/n,interval=n//8)
        assert manifest==read(path/"audit.json")["output_manifest"]
        h=rows(path/"tube.csv")
        histories[n,m]=h
        assert len(h)==7*n and all(v["step"]==i and v["time"]==i/n and v["accepted_dt"]==1/n for i,v in enumerate(h,1))
        rcr=[max(abs(6.25e-10*r["stage_capacitor_rate"]-r["stage_rcr_flow"]+r["stage_capacitor_pressure"]/3.2e8)/(t.PEAK/4) for r in h),
             max(abs(r["stage_rcr_pressure"]-r["stage_capacitor_pressure"]-8e7*r["stage_rcr_flow"])/20 for r in h)]
        state=t.physical(path,"eon",meshes,7*n,4,write=False,dt=1/n,interval=n//8)
        phys[n,m]=state
        close(max(rcr),state["circuit_error"])
        tr={v["step"]:v for v in state["trace"]}
        port={int(v["step"]):v for v in rows(path/"tube_pressure_faces.csv") if v["tag"]==2}
        disps={}
        phasors=[]
        strain=t.MATERIAL.lame_area_strain(20)
        for cy in (6,7):
            samples=[]
            for j in range(1,9):
                i=(cy-1)*n+j*n//8
                r=h[i-1]
                obs=tr[i]
                samples.append([4*r["endpoint_inlet_flow"],t.PEAK*obs["outlet"],port[i]["endpoint_mean_pressure"]+obs["dp"],
                                *obs["area"],r["endpoint_rcr_pressure"],r["endpoint_capacitor_pressure"]])
                field=t.recovered_state(path,f"tube_step{i}_solid",solid,True,4)
                disps[cy,j]=np.array([field[node].displacement for node in sorted(ifnodes)])
            z=np.exp(-2j*np.pi*np.arange(1,9)/8)@np.array(samples)/4
            phasors.append(z*t.PEAK/z[0])
        z=abs(phasors[1]-phasors[0])
        change=dict(flow_over_inlet=z[1]/t.PEAK,inlet_pressure_over_RQ=z[2]/20,area_over_static=max(z[3:-2])/strain,
                    interface_displacement_over_static_radius_change=max(np.linalg.norm(disps[6,j]-disps[7,j],axis=1).max() for j in range(1,9))/(.01*(math.sqrt(1+strain)-1)))
        for k,v in change.items(): assert math.isclose(v,summary["levels"][str(n)]["cycles"][m]["normalized_change"][k],rel_tol=1e-6,abs_tol=2e-13), (k,v)
        report["arms"][f"{n}/{m}"]=dict(log=run["log_sha256"],history=digest(path/"tube.csv"),audit_sha256=digest(path/"audit.json"),
                   corrections=audit["corrections"],ksp_iterations=audit["ksp_iterations"],max_ratio=audit["max_ratio"],rcr_residuals=rcr,
                   periodic=change,extra_circuit_and_capacitor_phasor_changes_over_20=list(z[-2:]/20))
    g=compare(phys[n,"candidate"],phys[n,"direct"])
    for k,v in g.items(): close(v,receipt["physical_gates"][k])
    assert max(g.values())<=1
    report["same_dt"][n]=dict(gates=g,comparison_sha256=digest(folder/"physical-comparison.json"),field_budget_fraction=0.,velocity_peak=0.)
acc=collections.defaultdict(list)
hot={}
def spot(arm,cycle,n,phase,a,b):
    key=f"{arm}/cycle{cycle}/{n}-{2*n}"
    st=hot.setdefault(key,dict(component=np.zeros(3),planes=collections.Counter(),radii=collections.Counter(),peak=None,phases=[]))
    phase_peak=0
    for (domain,node,name),v in a.items():
        if domain or name!="velocity": continue
        coord=a[domain,node,"coordinates"]; u=a[domain,node,"mesh_displacement"]
        xyz=tuple(round(x-y,11) for x,y in zip(coord,u))
        gid=coords[xyz]
        delta=np.array(b[domain,node,name])-v
        sq=delta@delta
        st["component"]+=delta**2
        st["planes"][xyz[0]]+=sq
        st["radii"][round(math.hypot(*xyz[1:]),7)]+=sq
        norm=math.sqrt(sq); phase_peak=max(phase_peak,norm)
        if st["peak"] is None or norm>st["peak"]["norm"]:
            st["peak"]=dict(norm=norm,time=cycle-1+phase/8,source_node=node,gmsh_node=gid,xyz=xyz,tags=sorted(faces[gid]),
                            fine_minus_coarse=delta.tolist(),coarse=v,fine=b[domain,node,name])
    st["phases"].append(phase_peak)

for phase in range(1,57):
    fields={}
    for n in ns:
        step=phase*n//8
        folder=root/f"dt-{n}"
        for m in methods:
            fields[n,m]=t.assembly.physical_fields(folder/m/f"tube_step{step}.vtu",4)
        measured=group(fields[n,"candidate"],fields[n,"direct"])
        rec=read(folder/"physical-comparison.json")["full_field_differences"][phase-1]
        assert rec["step"]==step
        stats=report["same_dt"][n]
        for k,(ms,peak) in measured.items():
            dom,name=k.split("/")
            qty,der=spec["regions"][dom][name]; limit=budget(t.FIXED,qty)*omega**der
            close(limit,rec[k]["limit"]);close(math.sqrt(ms),rec[k]["rms"]);close(peak,rec[k]["maximum"])
            stats["field_budget_fraction"]=max(stats["field_budget_fraction"],peak/limit,math.sqrt(ms)/limit)
            if k=="fluid/velocity":stats["velocity_peak"]=max(stats["velocity_peak"],peak)
        assert stats["field_budget_fraction"]<=1
    cycle=(phase-1)//8+1
    if cycle not in (1,7):continue
    for m in methods:
        for n in (32,64):
            a,b=fields[n,m],fields[2*n,m]
            for k,pair in group(a,b).items(): acc[m,cycle,n,k].append(pair)
            spot(m,cycle,n,(phase-1)%8+1,a,b)
for (m,c,n,k),v in acc.items():
    pair=dict(rms=math.sqrt(sum(x[0] for x in v)/8),maximum=max(x[1] for x in v))
    report["temporal"].setdefault(f"{m}/cycle{c}/{n}-{2*n}",{})[k]=pair
    if m=="candidate":
        rec=summary["starting" if c==1 else "periodic"][str(n)]["norms"][k]
        for name,x in pair.items():close(x,rec[name])
for k,st in hot.items():
    total=sum(st["component"])
    report["hotspots"][k]=dict(peak=st["peak"],phase_peaks=st["phases"],component_energy_fraction=(st["component"]/total).tolist(),
                               axial_plane_energy_fraction={x:v/total for x,v in st["planes"].items()},
                               radius_energy_fraction={x:v/total for x,v in st["radii"].items()})
for m in methods:
    for c in (1,7):
        for n in (32,64):
            a,b=histories[n,m],histories[2*n,m]
            item={}
            for field in ("endpoint_rcr_flow","endpoint_rcr_pressure","endpoint_capacitor_pressure"):
                delta=[b[2*i-1][field]-a[i-1][field] for j in range(1,9) for i in [(c-1)*n+j*n//8]]
                item[field]=dict(rms=math.sqrt(sum(x*x for x in delta)/8),maximum=max(map(abs,delta)))
            report["rcr_dt"][f"{m}/cycle{c}/{n}-{2*n}"]=item
print(json.dumps(report,sort_keys=True,allow_nan=False,indent=2))
