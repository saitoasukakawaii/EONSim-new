"""Independently recompute the EONSim C20 stage-10 128-core formal pairing."""

import argparse
import hashlib
import json
import math
import statistics
from pathlib import Path

SOURCE = "1304419f35ae7e60286daea567f578ffd2c1879e"
BINARY = "3d8afa27561bbb051e720d1866ce118938b01e655ac0c579e24ce18d57e7d5ce"
STEPS = list(range(1, 21))
ORDERS = ("AB", "BA", "AB")
CORE_COUNT = 128
MEMORY_RESERVE = 32 * 2**30
RSS_BUDGET = 140 * 2**30


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read_with_identity(root, identity, expected):
    data = (root / expected).read_bytes()
    require(identity["path"].endswith("/" + expected), f"Misplaced receipt: {expected}")
    require(hashlib.sha256(data).hexdigest() == identity["sha256"], f"Changed receipt: {expected}")
    return json.loads(data)


def checked_window(root, identity, dirname, arm, reference=None):
    path = f"{dirname}/qualification.json"
    row = read_with_identity(root, identity, path)
    require(row["job"] == "727" and row["arm"] == arm and row["tag"] == dirname,
            f"Unexpected run identity: {path}")
    require(row["eligible"] and not row["errors"] and row["exit_code"] == 0 and row["guard_error"] is None,
            f"Ineligible solver result: {path}")
    require(row["source"] == SOURCE and row["binary"] == BINARY, f"Wrong release: {path}")
    require(row["ranks"] == CORE_COUNT and row["layout"] == "128x1", f"Wrong layout: {path}")
    by_rank = row["bindings"]["cpu_by_rank"]
    require(set(by_rank) == {str(rank) for rank in range(CORE_COUNT)}
            and all(len(cpus) == 1 for cpus in by_rank.values())
            and {cpus[0] for cpus in by_rank.values()} == set(range(CORE_COUNT)),
            f"Unexpected actual CPU map: {path}")
    require(row["accepted_steps"] == STEPS and row["corrections"] == 40,
            f"Incomplete physical window: {path}")
    require(row["structural_modes"] == [6] and 0 < row["maximum_original_fraction"] <= 1,
            f"Failed original-equation or structural check: {path}")
    require(row["lowest"]["effective_headroom_bytes"] >= MEMORY_RESERVE
            and row["lowest"]["host_available_bytes"] >= MEMORY_RESERVE
            and 0 < row["rss_peak"] <= RSS_BUDGET, f"Resource guard failed: {path}")
    require(row["tree"]["parent_ranks"] == CORE_COUNT
            and row["tree"]["coupled_active_ranks"] == ([64] if arm == "A" else [1]),
            f"Wrong coupled coarse communicator: {path}")
    physical = row["qualification"]
    require(physical["checked_history_columns"] == 49
            and all(math.isfinite(x) and 0 <= x <= 1 for x in physical["physical_gates"].values()),
            f"Physical budget failure: {path}")
    phases = physical["full_field_differences"]
    require([phase["step"] for phase in phases] == [4, 8, 12, 16, 20], f"Missing saved phase: {path}")
    for phase in phases:
        fields = [value for key, value in phase.items() if key != "step"]
        require(len(fields) == 11 and all(
            0 <= detail["rms"] <= detail["maximum"] <= detail["limit"] for detail in fields),
            f"Incomplete or unqualified field evidence: {path}")
    require(all(math.isfinite(row[key]) and row[key] >= 0 for key in ("T_prepare", "T_job", "T_total"))
            and row["T_job"] > 0
            and math.isclose(row["T_total"], row["T_prepare"] + row["T_job"], abs_tol=1e-9),
            f"Inconsistent timing: {path}")
    if reference is not None:
        require(row["inputs"] == reference["inputs"] and row["bindings"] == reference["bindings"],
                f"Run input or rank binding changed: {path}")
    return row


def audit(root, allow_running):
    summary = json.loads((root / "formal-summary.json").read_text())
    require(summary["job"] == "727", "Unexpected Slurm job")
    require(summary["status"] == "qualified" or (allow_running and summary["status"] == "running"),
            f"Formal job did not qualify: {summary.get('error', summary['status'])}")
    warmups = []
    for identity, arm in zip(summary["warmups"], "AB"):
        warmups.append(checked_window(root, identity, f"warmup-{arm}", arm, warmups[0] if warmups else None))
    require(len(warmups) == len(summary["warmups"]), "Unexpected extra warmup")
    if not warmups and allow_running:
        return {"job": "727", "status": summary["status"], "warmups_verified": 0, "pairs": []}
    pairs = []
    for index, measurement in enumerate(summary["pairs"], 1):
        require(index <= len(ORDERS) and measurement["round"] == index
                and "".join(measurement["order"]) == ORDERS[index - 1], "Incorrect AB/BA/AB timing order")
        order = ORDERS[index - 1]
        rows = {arm: checked_window(root, identity, f"round-{index}-{arm}", arm, warmups[0])
                for identity, arm in zip(measurement["runs"], order)}
        if len(rows) < 2 or "comparison" not in measurement:
            require(allow_running, "Incomplete measured pair")
            continue
        pair_proof = read_with_identity(root, measurement["comparison"], f"round-{index}-comparison.json")
        require(all(0 <= x <= 1 for x in pair_proof["physical_gates"].values()), "Pair physical gate failed")
        a, b = rows["A"], rows["B"]
        solve_reduction = 100 * (a["T_job"] - b["T_job"]) / a["T_job"]
        total_reduction = 100 * (a["T_total"] - b["T_total"]) / a["T_total"]
        require(math.isclose(measurement["wall_reduction_percent"], solve_reduction, abs_tol=1e-8),
                "Recorded solve reduction disagrees with the two raw durations")
        pairs.append({"round": index, "order": order, "A_total_seconds": a["T_total"],
                      "B_total_seconds": b["T_total"], "A_peak_rss_bytes": a["rss_peak"],
                      "B_peak_rss_bytes": b["rss_peak"], "solve_reduction_percent": solve_reduction,
                      "end_to_end_reduction_percent": total_reduction})
    result = {"job": "727", "status": summary["status"], "warmups_verified": len(warmups), "pairs": pairs}
    if summary["status"] == "qualified":
        require(len(warmups) == 2 and len(pairs) == 3, "Missing qualified warmup or formal pair")
        median = statistics.median(x["solve_reduction_percent"] for x in pairs)
        require(math.isclose(summary["matched_median_wall_reduction_percent"], median, abs_tol=1e-8),
                "Recorded median disagrees with the three raw pairs")
        result["matched_median_solve_reduction_percent"] = median
        result["matched_median_end_to_end_reduction_percent"] = statistics.median(
            x["end_to_end_reduction_percent"] for x in pairs)
    return result


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("root", type=Path)
    cli.add_argument("--allow-running", action="store_true")
    args = cli.parse_args()
    print(json.dumps(audit(args.root, args.allow_running), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
