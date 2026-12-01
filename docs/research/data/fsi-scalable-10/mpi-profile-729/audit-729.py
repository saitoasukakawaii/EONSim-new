"""Recompute the PMPI counts and original FP64 residuals of C409 Job 729."""
import argparse
import ast
import csv
import json
import math
from pathlib import Path
import re

ARMS = ("baseline-710", "candidate-719")
OPERATIONS = ("MPI_Allreduce", "MPI_Iallreduce_start", "MPI_Alltoallv", "MPI_Wait", "MPI_Waitall")
AUDIT = Path("/home/shuoxing/fsi09-pr89-20261201-WSIDOkfv/frozen-fp64-audit-703/audit-existing-frozen.py")


def require(test, message):
    if not test:
        raise ValueError(message)


def read(path):
    return json.loads(path.read_text())


def original_api():
    parsed = ast.parse(AUDIT.read_text(), filename=str(AUDIT))
    split = next(i for i, row in enumerate(parsed.body) if isinstance(row, ast.Assign)
                 and any(isinstance(t, ast.Name) and t.id == "results" for t in row.targets))
    scope = {"__file__": str(AUDIT), "__name__": "frozen_original"}
    exec(compile(ast.Module(body=parsed.body[:split], type_ignores=[]), str(AUDIT), "exec"), scope)
    return scope


def counts(profile):
    by_rank = {}
    for path in profile.glob("mpi-rank-*.tsv"):
        with path.open(newline="") as stream:
            row = re.fullmatch(r"# world_rank=(\d+) world_size=64\n", stream.readline())
            require(row is not None, f"Missing rank identity: {path}")
            rank = int(row[1])
            require(rank not in by_rank and path.name == f"mpi-rank-{rank:04}.tsv", "Duplicated or mismatched rank")
            records = list(csv.DictReader(stream, delimiter="\t"))
            require(tuple(row["operation"] for row in records) == OPERATIONS, "PMPI operation list differs")
            by_rank[rank] = {r["operation"]: (int(r["calls"]), int(r["wall_ns"])) for r in records}
            require(all(v >= 0 for pair in by_rank[rank].values() for v in pair), "Invalid PMPI count or time")
    require(set(by_rank) == set(range(64)), "Partial rank coverage")
    totals = {op: [sum(row[op][idx] for row in by_rank.values()) for idx in (0, 1)] for op in OPERATIONS}
    return by_rank, totals


def main(root):
    summary = read(root / "mpi-profile-summary.json")
    declared = {row["label"]: row for row in summary["arms"]}
    require(summary["job"] == "729" and summary["disposition"] == "passed"
            and set(declared) == set(ARMS), "Job 729 summary or arms changed")
    caps = {arm: read(root / arm / "capture.json") for arm in ARMS}
    left, right = [caps[arm] for arm in ARMS]
    require(all(left[key] == right[key] for key in ("inputs", "partition", "history_sha256", "policy", "ranks"))
            and left["ranks"] == 64 and left["source"] != right["source"], "Unmatched equation, partition or builds")
    snap, partition = map(Path, left["command"][8:10])
    scope = original_api()
    sha = scope["sha"]
    require({k: sha(snap / k) for k in left["inputs"]} == left["inputs"]
            and {p.name: sha(p) for p in partition.iterdir() if p.is_file()} == left["partition"],
            "The original frozen input or partition changed")
    matrix = scope["matrix"](snap / "operator.petsc")
    b = scope["vector"](snap / "rhs.petsc")
    require(matrix.shape == (924953, 924953) and b.shape == (924953,), "C409 original shape differs")
    arms, all_counts = {}, []
    for arm in ARMS:
        cap = caps[arm]
        require(cap["job"] == "729" and cap["capture"] == "complete"
                and cap["binary"] == sha(root / arm / "replay_c"), "Replay identity is incomplete")
        eq = scope["outer_eq"](root / arm, cap, matrix, b)
        reported = declared[arm]
        require(reported["accepted"] and eq["passes"] and eq["wide_norm"] <= eq["limit"]
                and math.isclose(eq["fp64_norm"], reported["fp64_norm"], rel_tol=1e-13)
                and math.isclose(eq["wide_norm"], reported["wide_norm"], rel_tol=1e-13)
                and reported["iterations"] == 371 and reported["reason"] == 2
                and reported["structure_reason"] == 2 and reported["structure_modes"] == [6]
                and 0 <= reported["structure_relative"] <= 1e-3,
                f"Original C409 equation or structure gate differs: {arm}")
        by_rank, totals = counts(root / "mpi-tsv" / arm)
        counts_artifact = read(root / f"{arm}.mpi-counts.json")
        require(all(totals[key] == [counts_artifact["totals"][key][field] for field in ("calls_sum", "wall_ns_sum")]
                    for key in OPERATIONS), f"Per-rank PMPI sums differ: {arm}")
        all_counts.append(by_rank)
        arms[arm] = dict(counts=totals, original_equation=eq, source=cap["source"], replay_sha256=cap["binary"],
                         capture_sha256=sha(root / arm / "capture.json"), unique_world_ranks=len(by_rank))
    changes = {op: [all_counts[1][r][op][0] - all_counts[0][r][op][0] for r in range(64)] for op in OPERATIONS}
    require(all(sum(changes[op]) == summary["counter_comparison"][op]["candidate_minus_baseline_calls"]
                for op in OPERATIONS), "Driver and independent PMPI deltas differ")
    return dict(job="729", original_input=left["inputs"], baseline=ARMS[0], candidate=ARMS[1],
                summary_sha256=sha(root / "mpi-profile-summary.json"), archived_703_audit_sha256=sha(AUDIT),
                arms=arms, candidate_minus_baseline_rank_calls=changes)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("profile", type=Path)
    print(json.dumps(main(parser.parse_args().profile), indent=2, allow_nan=False))
