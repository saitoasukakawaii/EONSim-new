"""Derive compact per-run evidence and directly compare like-for-like reuse fields."""
import argparse
import csv
import json

from pathlib import Path

from compare import compare, read_fields, require


def collect(work):
    summary = json.loads((work / "summary.json").read_text())
    rows, comparisons = [], {}
    for case, spec in summary["cases"].items():
        folder = work / case
        runs = json.loads((folder / "runs.json").read_text())
        samples = {(r["pair"], r["mode"]): r for r in runs if r["pair"] >= 0}
        require(len(samples) == summary["pairs"] * len(spec["modes"]), "Incomplete run set")
        comparisons[case] = {}
        for (index, mode), r in sorted(samples.items()):
            rows.append(dict(case=case, pair=index, mode=mode,
                             **{k + "_s": v for k, v in r["times"].items()},
                             **r["counts"], max_field=max(r["field_delta"].values()),
                             max_diagnostic=max(r["diagnostic_delta"].values()),
                             max_linear_norm=r["max_linear_norm"]))
            for name, delta in (("fields", r["field_delta"]), ("diagnostics", r["diagnostic_delta"])):
                maxima = comparisons[case].setdefault(mode, {}).setdefault(name, {})
                for key, value in delta.items():
                    maxima[key] = max(maxima.get(key, 0), value)
        for before, after in (("base", "new"), ("base_reuse", "new_reuse"),
                              ("fresh", "new_reuse"), ("uncached", "new"),
                              ("native_probe", "new_reuse")):
            if before not in spec["modes"] or after not in spec["modes"]:
                continue
            label = f"{before}_to_{after}"
            detail = comparisons[case][label] = {"fields": {}, "diagnostics": {}, "faster": {}}
            for i in range(summary["pairs"]):
                r, s = samples[i, before], samples[i, after]
                require(r["counts"]["newton"] == s["counts"]["newton"], "Newton count changed")
                if before == "base_reuse":
                    for k in ("linear_iterations", "pc_refreshes", "pc_reuses",
                              "jacobian_assemblies", "factorizations", "pc_matrix_probes"):
                        require(r["counts"][k] == s["counts"][k], f"Policy count changed: {k}")
                for k, t in s["times"].items():
                    detail["faster"][k] = detail["faster"].get(k, 0) + int(t < r["times"][k])
                for a, b in zip(r["steps"], s["steps"], strict=True):
                    for k in a:
                        detail["diagnostics"][k] = max(detail["diagnostics"].get(k, 0), abs(a[k]-b[k]))
                delta = compare(*(read_fields(folder/f"{m}-{i}.vtu", spec["dual"]) for m in (before, after)))
                for k, v in delta.items():
                    detail["fields"][k] = max(detail["fields"].get(k, 0), v)
            for group in ("fields", "diagnostics"):
                require(max(detail[group].values()) < 2e-9, f"Difference in {case} {label} {group}")
    with (work / "runs.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(dict.fromkeys(k for row in rows for k in row)),
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    (work / "comparisons.json").write_text(json.dumps(comparisons, indent=2, allow_nan=False)+"\n")
    print(work.name, len(rows), "runs")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("work", type=Path)
    collect(parser.parse_args().work)
