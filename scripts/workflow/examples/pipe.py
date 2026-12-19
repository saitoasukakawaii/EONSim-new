"""Print a plan for an already prepared official pipe_3D case. Does not submit."""
import argparse
import json
from pathlib import Path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path, help="lumen.msh, wall.msh and prepared part<N>/")
    p.add_argument("--partition", required=True)
    p.add_argument("--ranks", type=int, default=32)
    p.add_argument("--minutes", type=int, required=True)
    p.add_argument("--mem-mb", type=int, required=True)
    p.add_argument("--disk-mb", type=int, required=True, help="per segment including raw outputs")
    p.add_argument("--binary", default="build/release/eonsim")
    p.add_argument("--max-residual", type=float, required=True)
    p.add_argument("--max-power", type=float, required=True)
    args = p.parse_args()
    name = "official_pipe3d_validation_01.yaml"
    inputs = [f"cases/fsi/{name}"] + [str(args.directory.resolve() / f) for f in
                                     ("lumen.msh", "wall.msh", f"part{args.ranks}")]
    cases = []
    start = 0
    for end in (1, 4, 20, 80):
        cmd = ["mpirun", "-n", "{ranks}", "--map-by", "core", "--bind-to", "core", "{binary}",
               "-case", "{inputs}/" + name, "-partition", "{inputs}/part{ranks}",
               "-output", "{work}/pipe.vtu", "-stop_after", str(end),
               "-checkpoint", "{work}/checkpoint", "-ksp_type", "preonly",
               "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist",
               "-snes_converged_reason", "-ksp_converged_reason", "-solver_report"]
        history = f"pipe_restart{start}.csv" if start else "pipe.csv"
        case = dict(id=f"pipe-{end}", command=cmd, binary=args.binary, inputs=inputs,
                    disk_mb=args.disk_mb, checkpoint="checkpoint", retries=1,
                    verify=dict(kind="fsi", path=history, first_step=start + 1, last_step=end,
                                dt=1e-4, start_time=start * 1e-4, max_residual=args.max_residual,
                                max_power=args.max_power))
        if start:
            cmd += ["-restart", "{checkpoint}"]
            case.update(needs=[f"pipe-{start}"], restart_from=f"pipe-{start}")
        cases.append(case)
        start = end
    print(json.dumps(dict(version=1, partition=args.partition, cases=cases,
                          defaults=dict(ranks=args.ranks, mem_mb=args.mem_mb,
                                        minutes=args.minutes)), allow_nan=False, indent=2))


if __name__ == "__main__":
    main()
