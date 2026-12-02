"""Direct-LU diagnostic keeping volume-stabilization time constant across two time steps."""
import argparse
import json
import math
import os
from pathlib import Path
import shlex
import shutil
import sys

import numpy as np

ORIGINAL = Path("/home/shuoxing/workspace/fsi-scalable-10-runs/temporal-A.5MewJgeT")
sys.path.insert(0, str(ORIGINAL))
import temporal as study

PRIOR_SHA = "4efdf0d5521e64883c288da117e889c0fa5dbce6a21108963a936336bbe70d9e"
SCHEME_RHO = .5
DT_LEVELS = (64, 128)


def calibrated_stabilization_time():
    af = 1 / (1+SCHEME_RHO)
    am = (3-SCHEME_RHO) / (2*(1+SCHEME_RHO))
    gamma = .5 + am-af
    return af*gamma/(DT_LEVELS[0]*am)


def velocity(folder, n, cycle):
    record = []
    for phase in range(1, study.SAMPLES+1):
        step = (cycle-1)*n+phase*(n//study.SAMPLES)
        fields = study.assembly.physical_fields(folder/f"tube_step{step}.vtu", study.RANKS)
        nodes = sorted(num for domain,num,name in fields if domain=="" and name=="velocity")
        value = np.array([fields["",i,"velocity"] for i in nodes])
        xv = np.array([fields["",i,"coordinates"][0]-fields["",i,"mesh_displacement"][0] for i in nodes])
        study.require(np.isfinite(value).all() and len(nodes)==154 and 30 in nodes, "A velocity support changed")
        record.append((nodes, xv, value))
    return record


def metric(source, cycle):
    a, b = [velocity(source[n],n,cycle) for n in DT_LEVELS]
    squares, section, peak = [], [], 0.
    probe = None
    for i, ((nodes,x,lo), (other,y,hi)) in enumerate(zip(a,b), 1):
        study.require(nodes == other and np.allclose(x,y,rtol=0,atol=1e-11), "Reference coordinates changed")
        delta = hi-lo
        node_sq = np.sum(delta**2,axis=1)
        on_section = np.isclose(x,.02,rtol=0,atol=1e-11)
        study.require(np.any(on_section) and on_section[nodes.index(30)], "Archived 20 mm section missing")
        squares.append(node_sq)
        section.append(node_sq[on_section])
        peak = max(peak, float(np.sqrt(node_sq.max())))
        if i==6:
            probe=dict(time_s=cycle-1+i/study.SAMPLES, vtu_mesh_node_id=30, delta_velocity_m_per_s=delta[nodes.index(30)].tolist())
    return dict(rms_m_per_s=float(np.sqrt(np.mean(squares))), peak_m_per_s=peak,
                x_20_mm_sum_squares_m2_per_s2=float(np.sum(section)), node_81_probe=probe)


def launch(n, part, meshes, prior, out):
    folder=out/f"dt-{n}"
    folder.mkdir()
    previous=prior/f"dt-{n}/direct"
    case=study.read(previous/"case.json")
    study.require(case["time"] == {"scheme":"generalized_alpha","rho_infinity":SCHEME_RHO}
                  and case["fsi"]["dt"] == 1/n and case["fsi"]["steps"] == study.CYCLES*n
                  and "stabilization_time_scale" not in case["fsi"] and "stabilization_tau" not in case["fsi"]
                  and case["fsi"]["stabilization_model"]=="volume", "Historical A discretization changed")
    case["fsi"]["stabilization_time_scale"]=calibrated_stabilization_time()
    study.save(folder/"case.json",case)
    for name in study.NAMES[1:]:
        shutil.copyfile(previous/name,folder/name)
        study.require(study.digest(previous/name)==study.digest(folder/name), "Mesh bytes changed")
    command=study.recipe(part, True)
    (folder/"launch.command").write_text(shlex.join(command)+"\n")
    measured=study.guard.run(folder, command, 420)
    run=dict(job=os.environ["SLURM_JOB_ID"],ranks=study.RANKS,command=command,
             log_sha256=study.digest(folder/"solve.log"),**measured)
    study.save(folder/"run.json",run)
    study.require(run["exit_code"]==0 and not run["guard_error"] and len(run["bindings"])==study.RANKS,
                  "Direct diagnostic launch failed")
    original=study.audit_corrections(folder,study.CYCLES*n,study.RANKS,study.LU)
    study.require(original["dofs"]==study.DOFS, "Direct diagnostic equation dimension changed")
    steady=study.periodic(folder,n,meshes)
    study.require(steady["steady"], "Fixed-stabilization result lacks a stable final period")
    return dict(original=dict(corrections=original["corrections"],max_ratio=original["max_ratio"]),
                periodic=steady,inputs={name:study.digest(folder/name) for name in study.NAMES},
                run=study.identity(folder/"run.json"),
                outputs=study.output_manifest(folder,study.CYCLES*n,study.RANKS,dt=1/n,interval=n//study.SAMPLES))


def main():
    p=argparse.ArgumentParser()
    p.add_argument("--run",type=Path)
    a=p.parse_args()
    prior=ORIGINAL/"temporal-734"
    receipt=study.pin(prior/"temporal-summary.json",PRIOR_SHA)
    study.require(receipt["steady_temporal_comparison_available"],"Original three temporal levels are incomplete")
    _,part,meshes=study.setup()
    fixed=calibrated_stabilization_time()
    summary=dict(scope="A mesh independent-LU stabilization sensitivity diagnostic",
                 original_734_sha256=PRIOR_SHA,dt_seconds=[1/n for n in DT_LEVELS],
                 fixed_stabilization_time_s=fixed, rho_infinity=SCHEME_RHO,
                 fixed_time_term_origin="reported rho=0.5 and dt=1/64 generalized-alpha fluid effective step",
                 binary=study.identity(study.ELF),ranks=study.RANKS)
    if not a.run:
        print(json.dumps(summary,indent=2))
        return
    study.guard.RANKS,study.guard.RSS_CAP=study.RANKS,8*study.guard.GIB
    study.require(sorted(os.sched_getaffinity(0))==list(range(study.RANKS)), "Physical CPU mask differed")
    summary["job"]=os.environ["SLURM_JOB_ID"]
    summary["levels"]={}
    for n in DT_LEVELS:
        summary["levels"][str(n)]=launch(n,part,meshes,prior,a.run)
        study.save(a.run/"diagnostic-progress.json",summary)
    summary["physical_velocity_comparison"]={}
    for c in (1,7):
        dynamic=metric({n:prior/f"dt-{n}/direct" for n in DT_LEVELS}, c)
        constant=metric({n:a.run/f"dt-{n}" for n in DT_LEVELS}, c)
        summary["physical_velocity_comparison"][str(c)]=dict(default_time_stabilization=dynamic,
                    fixed_time_stabilization=constant)
    study.save(a.run/"diagnostic-summary.json",summary)


if __name__=="__main__":
    main()
