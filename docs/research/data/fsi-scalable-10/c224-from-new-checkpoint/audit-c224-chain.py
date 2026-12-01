"""Independently verify the accepted cold-to-C224 MUMPS1 continuation chain."""
import argparse
import json
import math
from pathlib import Path
import sys

P0 = Path("/home/shuoxing/workspace/fsi-scalable-10-runs/c20-128-newpath-20261201T140247Z-KwKexf")
sys.path.insert(0, str(P0))
from c20_inputs import FIXED, LU, NAMES, audit_corrections, digest, identity, read, require
from paired_tube import physical, read_mesh
from summarize_c_windows import cycle_metrics
from tube_checkpoint import checkpoint_receipt, last_two_cycles
from tube_protocol import pressure_face_history, tube_stem
import benchmark_fsi_assembly as assembly

DT, RANKS = 1/32, 64
RECIPE = "56dfcf4c991fd33e2c09728dac9f5faa694187f340ec57a91ed8d41271c59e79"
BOUNDARIES = (0, 20, 32, 64, 128, 224)
KNOWN_JOBS = ("721", "723", "728", "733")
QUALITY = ("stage_min_fluid_j", "stage_min_solid_j", "endpoint_min_fluid_j", "endpoint_min_solid_j")


def original_recipe(cmd):
    command = cmd[:]
    checkpoint = command.index("-checkpoint") + 1
    command[checkpoint] = "<output generation>"
    if "-restart" in command:
        start = command.index("-restart")
        del command[start:start+2]
    return command


def original_inputs(path):
    case = read(path / "case.json")
    case["fsi"].pop("steps")
    case["fsi"].pop("checkpoint_interval")
    return case, {m: digest(path / m) for m in NAMES[1:]}


def phase_proof(result, start, end):
    phases = result["full_field_differences"]
    require([p["step"] for p in phases] == list(range(start+4, end+1, 4)) and all(len(p) == 12 for p in phases),
            "Missing a phase or physical field")
    require(len(result["history_maximum_difference"]) == 49 and result["pressure_face_differences"]
            and all(math.isfinite(v) and 0 <= v <= 1 for v in result["physical_gates"].values()),
            "Physical or history gate failed")
    for phase in phases:
        require(all(0 <= v["rms"] <= v["maximum"] <= v["limit"] and v["nodes"] > 0
                    for k,v in phase.items() if k != "step"), "Physical field norm exceeded budget")
    return dict(phases=[p["step"] for p in phases], fields_per_phase=11, history_columns=49,
                physical_gates=result["physical_gates"])


def check(directory, start, end, previous):
    q = read(directory / "qualification.json")
    data = directory / ("continuation" if start else "cold-start")
    run = read(data / "run.json")
    argv = run["command"]
    require(q["eligible"] and not q["errors"] and run["exit_code"] == 0 and not run["guard_error"]
            and q["arm"] == run["arm"] == "mumps1" and q["binary"] == run["binary"] == RECIPE
            and q["steps"] == end and run["start_step"] == start and run["steps"] == end and run["ranks"] == RANKS
            and set(run["thread_environment"].values()) == {"1"} and run["policy"] == FIXED,
            f"Run identity or eligibility mismatch at {start}–{end}")
    require(q["accepted_steps"] == list(range(start+1, end+1)) and digest(data/"solve.log") == q["log_sha256"] == run["log_sha256"],
            "Accepted run is incomplete or raw output changed")
    inputs = original_inputs(data)
    checkpoint = checkpoint_receipt(data/"checkpoint", end, RANKS)
    require(checkpoint == q["checkpoint"] and checkpoint["time"] == end*DT and checkpoint["next_dt"] == DT
            and sorted(int(rank) for rank in run["bindings"]) == list(range(RANKS))
            and q["minimum_headroom_bytes"] >= (32 << 30), "Broken checkpoint, rank set or memory reserve")
    generation = data/"checkpoint"/checkpoint["generation"]
    if previous:
        restart = Path(argv[argv.index("-restart")+1])
        require(restart == previous["generation"] and run["prefix_job"] == previous["job"],
                "Restart did not use the immediately previous new trajectory checkpoint")
        require(inputs == previous["inputs"] and run["partition"] == previous["partition"]
                and original_recipe(argv) == previous["recipe"], "Physical inputs, partition or recipe changed")
    else:
        require("-restart" not in argv, "Beginning of the new trajectory must be cold")
    correcs = audit_corrections(data,end,RANKS,FIXED,start)
    require(correcs["dofs"] == 924953 and q["structure"]["mode_counts"] == [6]
            and q["structure"]["setups"] == correcs["corrections"]
            and q["solver_tree"]["active_coupled_ranks"] == 1
            and all(int(row["ksp_reason"]) == 2 for row in correcs["rows"])
            and all(int(row["snes_reason"]) == 2 for row in correcs["solver_reports"]),
            "Original nonlinear, linear or structural gate failed")
    history_path = data / (tube_stem(start) + ".csv")
    history = assembly.history(history_path,end,DT,start)
    ports = pressure_face_history(data,history,[2],start)
    require(len(ports) == end-start, "Incomplete RCR pressure-face trajectory")
    quality = {key: min(row[key] for row in history) for key in QUALITY}
    require(all(0 < v and math.isfinite(v) for v in quality.values()), "ALE or solid determinant failed")
    proof_path = data/"physical-comparison.json"
    proof = phase_proof(read(proof_path),start,end)
    row = dict(job=q["job"], accepted=[start+1,end], time_s=[start*DT,end*DT], linear_corrections=correcs["corrections"],
               outer_iterations=correcs["ksp_iterations"], max_original_fraction=correcs["max_ratio"], quality_min=quality,
               qualification=identity(directory/"qualification.json"), history=identity(history_path),
               physical_comparison=identity(proof_path), field_and_history_proof=proof,
               checkpoint_manifest_sha256=checkpoint["manifest_sha256"], checkpoint_generation=checkpoint["generation"],
               checked_checkpoint_shards=len(checkpoint["rank_files"]))
    context = dict(job=q["job"], generation=generation, inputs=inputs, recipe=original_recipe(argv),
                   partition=run["partition"])
    return row, context


def two_cycles(directory):
    q = read(directory/"qualification.json")
    new = directory/"continuation"
    original = directory/"historical-projection"
    meshes = [read_mesh(new/name) for name in NAMES[1:]]
    result = {}
    for label, path, policy in (("candidate",new,FIXED),("archived_projection",original,LU)):
        state = physical(path,"eon",meshes,224,RANKS,write=False,start_step=128,dt=DT,interval=4)
        cycles = last_two_cycles(path,meshes,RANKS,128,state)
        actual = cycle_metrics(cycles,policy)
        stored = cycle_metrics(q["last_two_cycles"][label],policy)
        require(cycles["steady"] and set(actual) == set(stored)
                and all(0 <= v < 1e-3 and math.isclose(v,stored[k],rel_tol=1e-10,abs_tol=1e-13)
                        for k,v in actual.items()), "Recomputed final two-cycle metrics disagree")
        result[label] = actual
    require(sum(map(len,result.values())) == 8, "Expected eight historical criterion values")
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("stages", type=Path, nargs="+", help="chronological cold and continuation directories")
    args = parser.parse_args()
    require(len(args.stages) <= len(BOUNDARIES)-1, "Unexpected continuation sequence")
    results, context = [], None
    for index, directory in enumerate(args.stages):
        row, context = check(directory, BOUNDARIES[index], BOUNDARIES[index+1], context)
        require(index >= len(KNOWN_JOBS) or row["job"] == KNOWN_JOBS[index], "Unexpected pinned precursor job")
        results.append(row)
    end = BOUNDARIES[len(args.stages)]
    result = dict(end_step=end, end_time_s=end*DT, accepted_steps=end, segments=results,
                  total_original_corrections=sum(r["linear_corrections"] for r in results),
                  total_outer_iterations=sum(r["outer_iterations"] for r in results),
                  min_ALE_and_solid_J={k:min(row["quality_min"][k] for row in results) for k in QUALITY},
                  final_two_cycle_checks=two_cycles(args.stages[-1]) if end == 224 else None)
    print(json.dumps(result, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
