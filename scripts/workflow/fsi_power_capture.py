"""ASYNC diagnostic for one official pipe_3D cold step. Never a pipe release."""

import argparse
import contextlib
import csv
from fractions import Fraction
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import subprocess
import sys


RANKS = 32
PREFIX = "pipe_power_step1"
SIDES = ("fluid", "solid")
CLOCK = {"time": 1e-4, "accepted_dt": 1e-4, "evaluation_time": (2 / 3) * 1e-4}
POWER = ("interface_power", "body_power", "power_balance")
TERMS = "source,entity,node,component,velocity,fluid_residual,fluid_term,solid_residual,solid_term"
SUMS = ("step,time,accepted_dt,evaluation_time,rank,ranks,side,count,local_fp64,"
        "local_compensated,abs_sum,mpi_fp64,mpi_net_fp64")
# QUAL-01 A13, rank order then production order, geometry IDs only. Never reuse its values.
VISITS = "52ca609ebcd7de652c7fc8c2f66d0940524ccf39cb707d49b45ac28c0d64c755"
READER = "599d33c131149d67cfda660ee55c572b7d293d4dd1ac328170a0708217b10e83"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows(path, header=None):
    with path.open(encoding="ascii", newline="") as stream:
        reader = csv.reader(stream, strict=True)
        fields = next(reader, [])
        require(fields and all(fields) and len(fields) == len(set(fields))
                and (header is None or fields == header.split(",")), f"{path.name}: invalid header")
        for row in reader:
            require(len(row) == len(fields), f"{path.name}:{reader.line_num}: invalid width")
            yield dict(zip(fields, row))


def check_clock(row, key):
    require(row[key] == "1" and all(float(row[k]) == v for k, v in CLOCK.items()),
            "expected physical step 1, t=dt=1e-4 and generalized-alpha evaluation at 2dt/3")


def neumaier(values):
    total = correction = 0.0
    for x in values:
        y = total + x
        correction += (total - y) + x if abs(total) >= abs(x) else (x - y) + total
        total = y
    return total, total + correction


def fused_total(path, side):
    """Exact multiply-add rounded once per update, also on Python 3.12 without math.fma."""
    sign = -1 if side == "fluid" else 1
    total = 0.0
    for row in rows(path, TERMS):
        force = sign * Fraction(float(row[side + "_residual"]))
        total = float(Fraction(total) + force * Fraction(float(row["velocity"])))
    return total


def check_rank(work, rank, visits, locals_by_side):
    stem = f"{PREFIX}_rank{rank}"
    fluid, solid = rows(work / (stem + "_sums.csv"), SUMS)
    visits.update(f"rank={rank}\n".encode("ascii"))
    products = [[], []]
    path = work / (stem + "_terms.csv")
    for row in rows(path, TERMS):
        visits.update("{source},{entity},{node},{component}\n".format_map(row).encode("ascii"))
        for side, terms in zip(SIDES, products):
            terms.append(float(row[side + "_term"]))
    for side, summary, terms in zip(SIDES, (fluid, solid), products):
        check_clock(summary, "step")
        require(summary["rank"] == str(rank) and summary["ranks"] == str(RANKS)
                and summary["side"] == side and len(terms) == int(summary["count"]) > 0,
                f"{stem}: wrong rank, side or contribution count")
        local, compensated = neumaier(terms)
        absolute = neumaier(map(abs, terms))[1]
        require(math.isfinite(absolute) and compensated == float(summary["local_compensated"])
                and absolute == float(summary["abs_sum"]), f"{stem}: {side} Neumaier mismatch")
        reported = float(summary["local_fp64"])
        locals_by_side[side].append((path, local, reported))


def verify_power(work, repo):
    """Check one stream. The caller authenticates the attempt, inputs and raw manifest."""
    expected = {f"{PREFIX}_rank{r}_{kind}.csv" for r in range(RANKS) for kind in ("sums", "terms")}
    require({p.name for p in work.iterdir() if "_power_step" in p.name} == expected,
            "expected exactly 32 step-1 terms/sums pairs")
    history = work / "pipe.csv"
    record, = rows(history)
    check_clock(record, "step")
    require(all(math.isfinite(float(x)) for x in record.values()) and record["time_order"] == "2"
            and float(record["applied_pressure"]) == 50000, "invalid cold-start history")
    visits = hashlib.sha256()
    locals_by_side = {side: [] for side in SIDES}
    for rank in range(RANKS):
        check_rank(work, rank, visits, locals_by_side)
    require(visits.hexdigest() == VISITS, "unexpected rank/entity/node/component traversal signature")

    path = repo / "docs/research/data/fsi-qual-01/replay_power.py"
    require(hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest() == READER,
            "unregistered QUAL-01 power reader")
    spec = importlib.util.spec_from_file_location("qual01_power", path)
    reader = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(reader)
    # QUAL-01 checks both product signs, clock, counts, repeated MPI values, rounded
    # solid-minus-fluid and all three production history columns with exact rationals.
    with contextlib.redirect_stdout(sys.stderr):
        totals, mpi = reader.replay(work / PREFIX, history=history)
    metrics = dict(step=1, ranks=RANKS, **CLOCK)
    for side in SIDES:
        x = totals[side]
        require(x["count"] == 487962 and x["absolute"] > 0, f"{side}: missing exchange")
        # Allow contraction only when the same recurrence fits every rank on this side.
        by_rank = locals_by_side[side]
        fused = any(local != reported for _, local, reported in by_rank)
        if fused:
            for path, _, reported in by_rank:
                require(fused_total(path, side) == reported, f"{path.name}: {side} local FP64 mismatch")
        metrics[side + "_requires_fma"] = int(fused)
        local_abs = sum(abs(Fraction(value)) for _, _, value in by_rank)
        # Any binary summation order of 32 finite rank values, gamma_(n-1).
        error = mpi[side] - x["local"]
        require(abs(error) <= Fraction(31, 2**53 - 31) * local_abs,
                f"{side}: MPI total inconsistent with raw rank sums")
        metrics[side + "_count"] = x["count"]
        metrics[side + "_term_sum"] = float(x["terms"])
        metrics[side + "_local_sum"] = float(x["local"])
        metrics[side + "_abs_sum"] = float(x["absolute"])
        metrics[side + "_mpi"] = float(mpi[side])
        metrics[side + "_local_error"] = float(x["local"] - x["terms"])
        metrics[side + "_mpi_error"] = float(error)
    metrics["net"] = float(mpi["solid"] - mpi["fluid"])
    metrics["exact_term_net"] = float(totals["solid"]["terms"] - totals["fluid"]["terms"])
    require(all(map(math.isfinite, metrics.values())), "nonfinite power diagnostic")
    return record, metrics


def check_report(work, arm, record):
    lines = (work / "solver.stdout").read_text(encoding="utf-8").splitlines()

    def reports(prefix):
        for line in lines:
            if line.startswith(prefix):
                pairs = [token.split("=", 1) for token in line.split() if "=" in token]
                require(len(dict(pairs)) == len(pairs), "duplicate report field")
                yield dict(pairs)

    solver, = reports("solver_report ")
    step, = reports("fsi_step=")
    check_clock(step, "fsi_step")
    ksp, pc = ("preonly", "lu") if arm == "R" else ("fgmres", "fieldsplit")
    require((solver["ksp"], solver["pc"], solver["matrix_free"], solver["ranks"], solver["dofs"])
            == (ksp, pc, "0", "32", "288326"), "wrong effective solver or algebraic layout")
    ranks = list(reports("solver_rank_report "))
    require(sorted(int(r["rank"]) for r in ranks) == list(range(RANKS))
            and sum(int(r["owned"]) for r in ranks) == 288326, "incomplete solver rank reports")
    require(step["snes_iterations"] == record["snes_iterations"] and int(step["snes_iterations"]) > 0
            and all(float(step["stage_" + k]) == float(record["evaluation_" + k]) for k in POWER),
            "accepted solver record disagrees with pipe.csv")
    return int(solver["snes_reason"]) > 0 and int(solver["ksp_reason"]) > 0


def verify_attempt(args):
    from scripts.workflow import archive
    from scripts.workflow.common import input_digest, sha256, source
    from scripts.workflow.examples.fsi_auto import solver_options
    from scripts.workflow.fsi_evidence import digest, read

    work, inputs, binary, arm = args.work, args.inputs, args.binary, args.arm
    manifest = sha256(work.parent / "manifest.json")
    archive.check(work, manifest)
    launch = read(work / "launch.json")
    case, env = launch["case"], launch["env"]
    resources = case["resources"]
    require(case["id"] == f"power-{arm.lower()}-01" and digest(launch["source_sha"], 40)
            and launch["source_sha"] == source()
            and case["binary"] == str(binary) and case["binary_sha256"] == sha256(binary),
            "wrong arm, source or executable identity")
    require((resources["nodes"], resources["ranks"], resources["threads"]) == (1, 32, 1)
            and env["SLURM_NTASKS"] == "32" and env["SLURM_JOB_NUM_NODES"] == "1"
            and all(env[k] == "1" for k in ("SLURM_CPUS_PER_TASK", "OMP_NUM_THREADS",
                                            "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS")),
            "expected one node and 32 single-threaded ranks")
    expected = ["env", "-u", "PETSC_OPTIONS", "-u", "PETSC_OPTIONS_YAML", "mpirun", "-n", "32",
                "--map-by", "core", "--bind-to", "core", "--report-bindings", str(binary),
                "-case", str(inputs / "case.yaml"), "-partition", str(inputs / "part32"),
                "-output", str(work / "pipe.vtu"), "-stop_after", "1",
                "-checkpoint", str(work / "checkpoint"), "-fsi_power_audit_step", "1",
                *solver_options(arm, capture=False)]
    require(launch["argv"] == expected, "wrong cold-step command, binding or solver options")
    registry = read(args.repo / "docs/research/data/fsi-auto-01-12/registry.json")
    official = next(r["identity"] for r in registry["runs"] if r["run_id"] == "865")
    pinned = {"case.yaml": official["yaml_sha256"], **official["mesh_sha256"],
              "part32": registry["partition_reference"]["partition_tree"]}
    for name, signature in pinned.items():
        require(input_digest(inputs / name) == case["input_sha256"][name] == signature,
                f"wrong official input signature: {name}")
    decision = read(inputs / "decisions.json")[case["id"]]
    lock = decision["request"]["identity"]
    require(decision["decision"] == "RUN" and lock["case_id"] == "official-pipe3d-" + arm
            and lock["source_sha"] == launch["source_sha"]
            and lock["binary_sha256"] == case["binary_sha256"]
            and lock["solver_options"] == case["command"][case["command"].index("{binary}") + 1:],
            "wrong capture authorization or solver identity")
    rc = read(work / "run.exit")
    require(type(rc) is int and rc == 0, "no successful solver return")
    record, metrics = verify_power(work, args.repo)
    converged = check_report(work, arm, record)
    archive.check(work, manifest)
    return dict(status="PASS" if converged else "FAIL", metrics=metrics,
                reason=f"{arm} step 1 signed originals only" if converged else "solver divergence",
                case=case["id"], job_id=env["SLURM_JOB_ID"], source_sha=launch["source_sha"],
                binary_sha256=case["binary_sha256"], input_sha256=case["input_sha256"],
                manifest_sha256=manifest, visits_sha256=VISITS, reader_sha256=READER)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("work", type=Path)
    parser.add_argument("verdict", type=Path)
    for key in ("repo", "inputs", "binary"):
        parser.add_argument("--" + key, required=True, type=Path)
    parser.add_argument("--arm", required=True, choices=("R", "A"))
    args = parser.parse_args()
    require(not args.verdict.resolve().is_relative_to(args.work.resolve()), "verdict inside raw")
    try:
        sys.path.insert(0, str(args.repo.resolve(strict=True)))
        result = verify_attempt(args)
    except (ValueError, KeyError, TypeError, OSError, ArithmeticError, csv.Error, ImportError,
            AttributeError, RuntimeError, StopIteration, IndexError, subprocess.SubprocessError) as exc:
        result = dict(status="BLOCKED", reason=f"{type(exc).__name__}: {exc}"[:2000], metrics={})
    result.update(profile="signed_power_capture", arm=args.arm, full_qualification=False)
    with args.verdict.open("x", encoding="utf-8") as out:
        json.dump(result, out, allow_nan=False, indent=2)
        out.write("\n")
    return {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[result["status"]]


if __name__ == "__main__":
    raise SystemExit(main())
