"""Run separate processes for each candidate so failed setup never poisons other cases."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import shlex
import subprocess
import sys


CASES = {
    "B0": (
        "-pc_type asm -pc_asm_overlap 1 -sub_ksp_type preonly -sub_pc_type icc"
        " -sub_pc_factor_levels 3 -sub_pc_factor_mat_ordering_type rcm"
        " -sub_pc_factor_shift_type positive_definite"
    ),
    "B1": (
        "-pc_type bddc -pc_bddc_use_faces true"
    ),
    "B2": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_use_deluxe_scaling true"
        " -pc_bddc_adaptive_threshold 10 -sub_schurs_mat_solver_type mumps"
        " -pc_bddc_deluxe_zerorows true -pc_bddc_adaptive_nmin 1"
    ),
    "B3": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_levels 1 -pc_bddc_coarsening_ratio 2"
        " -pc_bddc_coarse_eqs_limit 1"
    ),
    "B4": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_levels 2 -pc_bddc_coarsening_ratio 2"
        " -pc_bddc_coarse_eqs_limit 1 -pc_bddc_coarse_pc_bddc_use_faces true"
    ),
    "B5": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_coarse_pc_type gamg"
        " -pc_bddc_coarse_pc_gamg_coarse_eq_limit 6"
    ),
    "B6": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_coarse_pc_type hypre"
        " -pc_bddc_coarse_pc_hypre_type boomeramg"
    ),
    "B7": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_use_deluxe_scaling true"
        " -pc_bddc_adaptive_threshold 10 -sub_schurs_mat_solver_type mumps"
        " -pc_bddc_deluxe_zerorows true -pc_bddc_adaptive_nmin 1 -pc_bddc_coarse_pc_type hypre"
        " -pc_bddc_coarse_pc_hypre_type boomeramg"
    ),
    "B8": (
        "-pc_type bddc -pc_bddc_use_faces true -pc_bddc_dirichlet_pc_type icc"
        " -pc_bddc_dirichlet_pc_factor_levels 1"
        " -pc_bddc_dirichlet_pc_factor_shift_type positive_definite -pc_bddc_neumann_pc_type icc"
        " -pc_bddc_neumann_pc_factor_levels 1"
        " -pc_bddc_neumann_pc_factor_shift_type positive_definite -pc_bddc_coarse_pc_type hypre"
        " -pc_bddc_coarse_pc_hypre_type boomeramg"
    ),
}

def record(line):
    def value(s):
        try:
            return int(s)
        except ValueError:
            return float(s)
    return {k: value(v) for k, v in re.findall(r"(\w+)=(\S+)", line)}


def parse(case, text, perf, count):
    result = {}
    loads = []
    # mpiexec can leave NUL padding before the last line on MPI_Abort.
    for line in text.replace("\x00", "\n").splitlines():
        if line.startswith(("wall ", "cost ")):
            result.update(record(line))
        if "load index=" in line:
            loads.append(record(line[line.index("load index="):]))
    result["loads"] = loads
    result["levels"] = [list(map(int, sizes)) for sizes in
                        re.findall(r"Global dofs sizes: all (\d+) interface (\d+) coarse (\d+)", text)]
    result["unused"] = re.findall(r"Option left: name:(\S+)", text)
    result["events"] = {}
    for line in perf.splitlines():
        if line.startswith(("PCBDDC", "PCApply ", "PCSetUp ", "KSPSolve ")):
            row = re.sub(r"^(\w+) (l\d+) ", r"\1_\2 ", line).split()
            if len(row) < 10 or not row[1].isdigit():
                continue
            result["events"][row[0]] = dict(max_calls=int(row[1]), max_s=float(row[3]),
                                            imbalance=float(row[4]), reductions=float(row[9]))
    coarse = re.search(r"Mat Object: \(pc_bddc_coarse_\).*?rows=(\d+), cols=\d+\s+"
                       r"total: nonzeros=(\d+)", text, re.S)
    if coarse and result["levels"] and int(coarse[1]) == result["levels"][0][2]:
        result["coarse_nnz"] = int(coarse[2])
    result["iterations"] = sum(q["its"] for q in loads)
    result["residual_max"] = max((q["true_residual"] for q in loads), default=None)
    result["field_max"] = max((q["solution_difference"] for q in loads), default=None)
    ok = (len(loads) == count and all(q["accepted"] and q["true_residual"] <= 1e-9
          and math.isfinite(q["solution_difference"]) for q in loads)
          and result.get("reconstruction", 1.) < 1e-12 and "solve_s" in result)
    levels = {"B0": 0, "B3": 2, "B4": 3}.get(case, 1)
    activated = (len(result["levels"]) == levels and not result["unused"] and
                 (case not in ("B2", "B7") or "PCBDDCAdap" in result["events"]) and
                 (case not in ("B6", "B7", "B8") or "type: hypre" in text) and
                 (case != "B5" or "type: gamg" in text) and
                 (case not in ("B8", "B0") or "type: icc" in text))
    result["status"] = "accepted" if ok and activated else "inactive" if ok else "failed"
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("out", type=Path)
    parser.add_argument("--ranks", type=int, default=8)
    parser.add_argument("--contrast", type=float, default=1.)
    parser.add_argument("--loads", type=int, default=3)
    parser.add_argument("--mesh", nargs=3, type=int, default=(16, 8, 2))
    parser.add_argument("--thickness", type=float, default=.06)
    parser.add_argument("--cases", nargs="+", choices=CASES, default=list(CASES))
    parser.add_argument("--timeout", type=float, default=120.)
    args = parser.parse_args()
    if args.ranks < 1 or args.loads < 1 or args.timeout <= 0 or len(set(args.cases)) != len(args.cases):
        parser.error("Invalid run size or repeated case")
    args.out.mkdir(parents=True, exist_ok=False)
    digest = hashlib.sha256(args.exe.read_bytes()).hexdigest()
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    rows = []
    for case in args.cases:
        cmd = ["mpiexec", "-n", str(args.ranks), str(args.exe.resolve()),
               "-wall_contrast", str(args.contrast), "-wall_thickness", str(args.thickness),
               "-wall_loads", str(args.loads), "-wall_nx", str(args.mesh[0]),
               "-wall_ny", str(args.mesh[1]), "-wall_nz", str(args.mesh[2]),
               *shlex.split(CASES[case]), "-ksp_gmres_restart", "90", "-pc_view",
               "-log_view", ":" + case + ".perf", "-options_left", "-skip_petscrc"]
        path = args.out / (case + ".log")
        with path.open("w") as log:
            try:
                code = subprocess.run(cmd, cwd=args.out, env=env, stdout=log,
                                      stderr=subprocess.STDOUT, timeout=args.timeout).returncode
            except subprocess.TimeoutExpired:
                code = 124
        text = path.read_text(errors="replace")
        perf = args.out / (case + ".perf")
        row = parse(case, text, perf.read_text(errors="replace") if perf.exists() else "", args.loads)
        row.update(case=case, code=code, sha256=digest, args=cmd[4:])
        if code:
            row["status"] = "timeout" if code == 124 else "failed"
        rows.append(row)
        print(case, row["status"], row["iterations"], row["residual_max"], row["levels"], flush=True)
    (args.out / "data.json").write_text(json.dumps(rows, indent=2) + "\n")
    cols = ["case", "status", "ranks", "dofs", "contrast", "local_min", "local_max",
            "reconstruction", "iterations", "residual_max", "field_max", "setup_s", "solve_s",
            "peak_rank_mib", "coarse_nnz", "levels"]
    with (args.out / "summary.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=cols, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    return int(any(r["status"] != "accepted" for r in rows))


if __name__ == "__main__":
    sys.exit(main())
