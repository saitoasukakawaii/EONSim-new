"""Reread terminal allocation and raw outputs; issue the only final 15% verdict."""
import os
from pathlib import Path
import sys
import tempfile
import common as c

def main(job):
    c.require(job.isdecimal(),"Expected formal Slurm job ID")
    terminal=c.terminal(job)
    out=c.HERE/f"job-{job}"
    c.require((out/"exit-code.txt").read_text().strip()=="0","Formal batch failed")
    state=c.read(out/"run-status.json")
    c.require(state["status"]=="completed_pending_independent_postflight" and state["job"]==job and
              [r["order"] for r in state["rounds"]]==[list(o) for o in c.ORDER],"Missing warmups, ordering or arm")
    release=c.read(c.formal.pinned(state["gate"]))
    c.require(release["terminal"]==c.terminal("748") and release["gate"]=="qualified_positive_four_step_screen","748 release")
    for e in release["evidence"]: c.formal.pinned(e)
    specs,cmd,_,lu=c.templates()
    c.require(cmd=={"A":release["command_A"],"B":release["command_B"]},"Formal release argv")
    meshes=c.reference(lu); rows=c.numa_rows(out)
    allocation=c.read(out/"allocation.json")
    fields=c.formal.slurm_fields(allocation["slurm"]["job"])
    c.require(fields["JobId"]==job and fields["NodeList"]=="node01" and fields["NumCPUs"]=="128" and
              fields["OverSubscribe"]=="NO" and allocation["active"]==[f"{job}|RUNNING|node01"] and
              sorted(rows)==list(range(128)) and len({(v[0],v[1]) for v in rows.values()})==128,"Exclusive physical resources")
    dest=Path(tempfile.mkdtemp(prefix=f"postflight-{job}-",dir=c.HERE))
    c.release(dest)
    result=dict(job=job,status="incomplete",terminal=terminal,reference=c.identity(c.OLD_LU/"window.json"),
                gate=state["gate"],elf=c.identity(c.ELF),arm_profiling="Both clean; A exact 732, B same 677 solver options except restart 180 and Release",rounds=[])
    samples=[];anchors={};end=0
    try:
        for i,order in enumerate(c.ORDER):
            label=f"round-{i}" if i else "warmup"
            group=dict(index=i,order=list(order),arms={})
            result["rounds"].append(group)
            for arm in order:
                folder=out/f"{label}-{arm}"
                checks,t,bind=c.raw(folder,20,arm,job,cmd[arm],specs[arm],rows,c.OLD_LU,meshes)
                c.compare_files(folder,checks)
                wall=c.read(folder/"guard-clock.json")
                c.require(end<=wall["begin"]<wall["end"] and wall["end"]-wall["begin"]+1e-6>=t["T_job"],
                          "Overlapping launches or inconsistent clock")
                end=wall["end"]
                c.require(t==state["rounds"][i]["arms"][arm] and bind==anchors.setdefault(arm,bind) and
                          c.read(folder/"qualification.json")==dict(job=job,arm=arm,index=i,eligible=True,**t),
                          "Warmup anchor or original formal result changed")
                group["arms"][arm]=dict(t,raw_files=[c.identity(folder/n) for n in
                    ("qualification.json","run.json","solve.log","resources.json","guard-clock.json",*(k+".json" for k in checks))])
            norms=c.phases(c.physical(out/f"{label}-B",out/f"{label}-A",20,meshes,(128,64)),20)
            comparison=out/f"{label}-comparison.json"
            c.require(c.plain(norms)==c.read(comparison),"Cross-layout pair comparison changed")
            group["comparison"]=c.identity(comparison)
            if i: samples.append(group["arms"])
        result["result"]=c.verdict(samples)
        c.require(result["result"]["medians"]==state["measured_medians"],"Formal timing reconstruction differs")
        result["status"]="qualified_measurement"
    except Exception as e:
        result["error"]=str(e)
        raise
    finally:
        path=dest/"independent-result.json";c.save(path,result);print(path,c.digest(path))
    print(result["result"],flush=True)
if __name__=="__main__": main(sys.argv[1])
