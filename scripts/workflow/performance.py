"""Compare launcher-to-exit wall seconds from complete, isolated AB/BA runs."""

import csv
import io
import math
import re
from collections import defaultdict
from statistics import median


def _compare(cases, results):
    # A missing arm disqualifies the entire group. Never select the fastest
    # surviving pairs out of a failed or incomplete experiment.
    if len(cases) not in (2, 6, 10):
        raise ValueError("expected 1, 3 or 5 complete pairs")
    timings = {}
    order = {}
    reference = None
    for case in cases:
        result = results[case["id"]]
        pair = case["pair"]
        resources = case["resources"]
        node = result.get("nodelist")
        if result["status"] != "PASS":
            raise ValueError(f"{case['id']} did not pass verification")
        if not node or node in ("unknown", "(null)", "None assigned", "N/A"):
            raise ValueError("missing node identity")
        if not resources["exclusive"] or result.get("ranks") != resources["ranks"]:
            raise ValueError("missing exclusive allocation or rank mismatch")
        binary = case.get("binary_sha256")
        if not pair["signature"] or not re.fullmatch("[0-9a-f]{64}", binary or ""):
            raise ValueError("missing fixed-window signature or binary digest")
        inputs = case.get("input_sha256")
        if not isinstance(inputs, dict) or "restart_from" in case:
            raise ValueError("missing staged inputs or restarted timing window")
        identity = (node, binary, pair["signature"], resources, inputs)
        if reference is not None and reference != identity:
            raise ValueError("different hosts, executable, window, inputs or resource settings")
        reference = identity
        elapsed = result.get("elapsed_s")
        if type(elapsed) not in (int, float) or not math.isfinite(elapsed) or elapsed <= 0:
            raise ValueError("invalid launcher wall time")
        sequence = result.get("sequence")
        if type(sequence) is not int or sequence in order or result.get("attempt") != 1:
            raise ValueError("ambiguous launch order or retried run")
        key = (pair["index"], pair["arm"])
        order[sequence] = key
        timings[key] = (case["id"], elapsed)

    indices = range(1, len(cases) // 2 + 1)
    expected = [(i, arm) for i in indices for arm in ("AB" if i % 2 else "BA")]
    if [order[s] for s in sorted(order)] != expected:
        raise ValueError("expected alternating AB/BA order from pair 1")
    rows = []
    for i in indices:
        a, ta = timings[i, "A"]
        b, tb = timings[i, "B"]
        ratio = ta / tb
        if not math.isfinite(ratio) or ratio <= 0:
            raise ValueError("invalid measured ratio")
        rows.append(dict(index=i, A=a, B=b, A_s=ta, B_s=tb, A_over_B=ratio))
    ratios = [row["A_over_B"] for row in rows]
    return dict(status="SCREEN" if len(rows) == 1 else "PAIRED",
                median_A_over_B=median(ratios), min_A_over_B=min(ratios),
                max_A_over_B=max(ratios), pairs=rows)


def compare(plan: dict, results: dict) -> dict:
    groups = defaultdict(list)
    for case in plan["cases"]:
        if case.get("pair"):
            groups[case["pair"]["group"]].append(case)
    summary = {}
    for group, cases in groups.items():
        try:
            summary[group] = _compare(cases, results)
        except ValueError as exc:
            summary[group] = dict(status="EXCLUDED", reason=str(exc), pairs=[])
    return summary


def table(summary: dict) -> str:
    output = io.StringIO()
    writer = csv.DictWriter(output, ["group", "status", "index", "A", "B",
                                     "A_s", "B_s", "A_over_B", "reason"])
    writer.writeheader()
    for group, item in summary.items():
        for row in item["pairs"] or [{}]:
            writer.writerow(dict(group=group, status=item["status"],
                                 reason=item.get("reason", ""), **row))
    return output.getvalue()
