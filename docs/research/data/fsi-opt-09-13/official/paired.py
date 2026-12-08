"""Measure three alternating pairs of standalone four-step official runs."""
import argparse
import json
from pathlib import Path
import statistics
import subprocess
import sys

import pilot

ORDERS = (("baseline","tuned"),("tuned","baseline"),("baseline","tuned"))


def read(path):
    return json.loads(path.read_text())


def summarize_ratios(pairs, timer):
    ratios = [p["arms"]["tuned"][timer]/p["arms"]["baseline"][timer] for p in pairs]
    return {"ratios_tuned_over_baseline":ratios, "median":statistics.median(ratios),
            "minimum":min(ratios), "maximum":max(ratios)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("exe","mpiexec","case","partition","work"):
        parser.add_argument("--"+name,type=Path,required=True)
    parser.add_argument("--ranks",type=int,default=8)
    parser.add_argument("--reserve-gib",type=float)
    args=parser.parse_args()
    if not __debug__:
        parser.error("Run without -O for numerical auditing")
    root=args.work.resolve()
    root.mkdir(parents=True,exist_ok=True)
    if any(root.iterdir()):
        parser.error("Paired work directory must be empty")
    command=[sys.executable,Path(pilot.__file__), "--exe",args.exe.resolve(),"--case",args.case.resolve(),
             "--partition",args.partition.resolve(),"--mpiexec",args.mpiexec.resolve(),"--ranks",str(args.ranks),"--steps","4"]
    if args.reserve_gib is not None:
        command+=["--reserve-gib",str(args.reserve_gib)]
    # Each invocation starts a new MPI job and solver from the same initial state.
    for index,order in enumerate(ORDERS,1):
        for arm in order:
            work=root/f"pair-{index}"/arm
            flags=["--tuned"] if arm=="tuned" else []
            print(f"Launching pair {index} {arm}",flush=True)
            subprocess.run(command+["--work",work]+flags,check=True)
    # Delay full VTU readback until after all six timed jobs have finished.
    pairs=[]
    identity=None
    option_sets={}
    for index,order in enumerate(ORDERS,1):
        folder=root/f"pair-{index}"
        pair={"order":list(order),"arms":{}}
        for arm in order:
            work=folder/arm
            receipt=read(work/"result.json")
            audit=read(work/"audit/audit.json")
            values={k:receipt[k] for k in ("binary_sha256","mpiexec_sha256","input_sha256","partition_sha256",
                                           "ranks","requested_steps","reserve_bytes")}
            if identity is None:
                identity=values
            if values!=identity:
                raise ValueError("Arm input, binary or launch configuration changed")
            flags=option_sets.setdefault(arm,receipt["options"])
            if flags!=receipt["options"]:
                raise ValueError("An arm changed its options between repetitions")
            pair["arms"][arm]={k:audit[k] for k in ("accepted_loop_seconds","newton_corrections","field_checks",
                "total_ksp_iterations","per_correction_ksp_range","worst_original_residual_to_gate",
                "failed_ksp_attempts","policy_counts","peak_rank_rss_bytes","evidence_log_sha256","endpoint_csv_sha256")}
            pair["arms"][arm]["startup_inclusive_wall_seconds"]=receipt["trajectory"]["wall_seconds"]
        tuned=folder/"tuned"
        pilot.compare_reference(tuned,folder/"baseline",4,read(tuned/"result.json"))
        comparison=read(tuned/"field-comparison.json")
        metrics=[(v["relative_l2"],int(step),name) for step,fields in comparison["endpoints"].items()
                 for name,v in fields.items()]
        assert len(metrics)==36 and comparison["passed"]
        worst,step,name=max(metrics)
        pair["native_field_checks"]={"passed":len(metrics),"max_relative_l2":worst,"step":step,"field":name,
                                     "comparison_sha256":pilot.sha(tuned/"field-comparison.json")}
        pairs.append(pair)
    result={"scope":"Three sequential cold-start process pairs on one local host; filesystem caches left in place. Native VTU each step, no checkpoints.",
            "identity":identity,"solver_options":option_sets,"pairs":pairs,
            "ratios":{key:summarize_ratios(pairs,key) for key in ("accepted_loop_seconds","startup_inclusive_wall_seconds")}}
    (root/"paired.json").write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result["ratios"]),flush=True)


if __name__=="__main__":
    main()
