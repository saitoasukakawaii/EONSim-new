"""Summarize one complete -pc_block_trace stderr stream on the compute host."""
import argparse
import json
import math
from collections import defaultdict
from statistics import median


def summarize(lines, ranks):
    if ranks < 1:
        raise ValueError("invalid communicator")
    samples = defaultdict(dict)
    roots = set()
    totals = defaultdict(float)
    seen = set()
    for line in lines:
        if "block_trace_invalid" in line:
            raise ValueError("unbalanced or incomplete trace")
        if "block_trace " not in line:
            continue
        tokens = line.split("block_trace ", 1)[1].split()
        row = dict(token.split("=", 1) for token in tokens)
        if len(tokens) != len(row) or len(row) != 10:
            raise ValueError("malformed trace")
        rank, attempt, correction, obj, calls, its = (
            int(row[k]) for k in ("rank", "attempt", "correction", "object", "calls", "its"))
        inc, own = float(row["inclusive"]), float(row["self"])
        if not (0 <= rank < ranks and min(attempt, correction, calls) > 0 and its >= 0
                and 0 <= own <= inc and math.isfinite(inc)):
            raise ValueError("invalid timing")
        prefix, role = row["prefix"], row["role"]
        key = (attempt, correction, prefix, role)
        identity = (key, rank, obj)
        if identity in seen or rank in samples[key]:
            raise ValueError("duplicate or ambiguous object")
        seen.add(identity)
        samples[key][rank] = (calls, its, inc, own)
        local = (attempt, correction, rank)
        totals[local] += own
        if (prefix, role) == ("-", "KSPSolve"):
            if calls != 1:
                raise ValueError("unexpected outer solve count")
            roots.add(local)
    if not roots or roots != totals.keys():
        raise ValueError("missing root")
    for attempt, correction, rank in roots:
        root = samples[attempt, correction, "-", "KSPSolve"][rank][2]
        if not math.isclose(root, totals[attempt, correction, rank], abs_tol=1e-10, rel_tol=1e-9):
            raise ValueError("same-rank stack does not close")
    result = []
    for (attempt, correction, prefix, role), per_rank in sorted(samples.items()):
        if len(per_rank) != ranks and prefix == "-":
            raise ValueError("incomplete root communicator")
        item = dict(attempt=attempt, correction=correction, prefix=prefix, role=role,
                    participants=len(per_rank))
        for name, values in zip(("calls", "iterations", "inclusive", "self"), zip(*per_rank.values())):
            item[name] = dict(min=min(values), median=median(values), max=max(values))
        result.append(item)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stderr", type=argparse.FileType("r"))
    parser.add_argument("--ranks", type=int, required=True)
    args = parser.parse_args()
    print(json.dumps(summarize(args.stderr, args.ranks), allow_nan=False))
