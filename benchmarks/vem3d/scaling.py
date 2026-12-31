"""Strong/weak scaling of actual VEM3D time steps. Python standard library only."""
import argparse
import json
import math
import os
from pathlib import Path
from statistics import median
import subprocess
import time


def run(args, ranks, shape):
    if args.tasks_per_node:
        if ranks % args.tasks_per_node:
            raise ValueError("rank count must be a multiple of --tasks-per-node")
        nodes = ranks // args.tasks_per_node
        command = ["srun", "--exclusive", "--kill-on-bad-exit=1", "--mpi=pmix", "--cpu-bind=cores", "-N", str(nodes),
                   "-n", str(ranks), "--ntasks-per-node", str(args.tasks_per_node)]
    else:
        command = [args.mpiexec, "-n", str(ranks)]
        if args.bind_cores:
            command += ["--map-by", "core", "--bind-to", "core"]
    command += [str(args.executable.resolve()), "-nx", str(shape[0]), "-ny", str(shape[1]),
                "-nz", str(shape[2]), "-steps", str(args.steps), "-ksp_type", "gmres",
                "-pc_type", "jacobi", "-ksp_rtol", "1e-10", "-ksp_atol", "1e-14"]
    start = time.perf_counter()
    process = subprocess.run(command, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                             timeout=args.timeout, env=dict(os.environ, OMP_NUM_THREADS="1",
                             OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1"))
    wall = time.perf_counter() - start
    reports = [line[len("VEM3D_SCALE "):] for line in process.stdout.splitlines()
               if line.startswith("VEM3D_SCALE ")]
    if process.returncode or len(reports) != 1:
        raise RuntimeError(f"{command} failed ({process.returncode})\n{process.stdout[-5000:]}")
    r = json.loads(reports[0])
    if any(not math.isfinite(x) for x in r.values()) or min(r["total_s"], r["solve_s"]) <= 0:
        raise ValueError("Invalid benchmark values")
    if (r["ranks"] != ranks or r["steps"] != args.steps or [r["nx"], r["ny"], r["nz"]] != shape
            or r["cells"] != 2*math.prod(shape)
            or r["dofs"] != 6*math.prod(n+1 for n in shape) or r["candidates"] != shape[0]*shape[1]):
        raise ValueError("Incorrect rank count, partition size, contact area or step count")
    if args.tasks_per_node and (r["nodes"] != nodes or
                                not r["min_node_ranks"] == r["max_node_ranks"] == args.tasks_per_node):
        raise ValueError("MPI shared-memory domains do not match requested Slurm placement")
    return dict(r, wall_s=wall, command=command)


def measure(args, mode):
    # Interleave the sizes to avoid measuring all replicates of one
    # concurrency level at a particular point of a long allocation.
    samples = {p: [] for p in args.ranks}
    baseline = args.ranks[0]
    first = {}
    for repeat in range(args.repeat):
        for p in (args.ranks if repeat % 2 == 0 else reversed(args.ranks)):
            shape = list(args.shape)
            if mode == "weak":
                if p % baseline:
                    raise ValueError("Weak scaling needs integer multiples of the first rank count")
                shape[0] *= p // baseline
            r = run(args, p, shape)
            ref = first.setdefault(tuple(shape), r)
            for key in ("strain_J", "kinetic_J", "loss_J", "min_j", "peak_N", "friction_N", "peak_friction_N"):
                if not math.isclose(ref[key], r[key], rel_tol=2e-8, abs_tol=1e-10):
                    raise ValueError(f"Result differs for the same mesh: {key}, {ref[key]} vs {r[key]}")
            samples[p].append(r)
            print("sample", json.dumps(r, allow_nan=False), flush=True)
            print(mode, p, r["nodes"], r["cells"], repeat+1, "total_s", r["total_s"],
                  "krylov", r["krylov"], flush=True)
    summary = []
    for p, runs in samples.items():
        row = dict(ranks=p, nodes=runs[0]["nodes"], cells=runs[0]["cells"], dofs=runs[0]["dofs"],
                   max_rank_peak_mib=max(r["rank_peak_mib"] for r in runs))
        for key in ("contact_ranks", "max_rank_candidates", "min_owned", "max_owned", "max_rank_ghosts"):
            row[key] = runs[0][key]
        for field in ("mesh_s", "total_s", "solve_s", "wall_s"):
            row[field] = median(r[field] for r in runs)
        for field in ("total_s", "solve_s", "wall_s"):
            ratio = (summary[0] if summary else row)[field]/row[field]
            row[field+"_efficiency"] = ratio*(baseline/p if mode == "strong" else 1)
            if mode == "strong":
                row[field+"_speedup"] = ratio
        summary.append(row)
    print(json.dumps(summary), flush=True)
    return dict(summary=summary, runs=samples)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--executable", required=True, type=Path)
    parser.add_argument("--mpiexec", default="mpiexec")
    parser.add_argument("--bind-cores", action="store_true", help="Open MPI one rank per core")
    parser.add_argument("--tasks-per-node", default=0, type=int, help="Use srun, PMIx and full nodes")
    parser.add_argument("--ranks", type=int, nargs="+", default=[1, 2, 4])
    parser.add_argument("--shape", type=int, nargs=3, default=[16, 12, 6])
    parser.add_argument("--steps", type=int, default=4)
    parser.add_argument("--repeat", type=int, default=3)
    parser.add_argument("--timeout", type=int, default=1800)
    parser.add_argument("--mode", choices=["strong", "weak", "both"], default="both")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()
    if (min(*args.ranks, *args.shape, args.steps, args.repeat, args.timeout) < 1
            or args.ranks != sorted(set(args.ranks)) or args.tasks_per_node < 0):
        parser.error("Use positive dimensions and strictly increasing rank counts")
    result = {}
    for mode in (["strong", "weak"] if args.mode == "both" else [args.mode]):
        result[mode] = measure(args, mode)
        if args.output:
            args.output.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
