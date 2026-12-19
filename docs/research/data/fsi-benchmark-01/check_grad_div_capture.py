#!/usr/bin/env python3
"""Independently check the compatibility arm's saved signed residual rows."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_residual_capture import check, extract_fixture, rows
from replay_residual import SWAP, json_arrays, load_json
from residual_terms import Stage, volume_terms
from spatial_velocity import digest, require


def inspect_cell(cell, fixture, base_dir, candidate_dir):
    cell_id, ids = cell["cell_id"], cell["node_ids"]
    data, _, dt, rho, mu, _, _ = extract_fixture(fixture / "sv_stage" / f"{cell_id}.tet", cell_id, ids)
    x = data[:, :3] + data[:, 3:6]
    u, p, a, w = data[:, 6:9], data[:, 9], data[:, 10:13], data[:, 13:16]
    eon, diag = volume_terms(Stage(x, u, p, a, w), "eonsim", dt, rho, mu)
    sv, _ = volume_terms(Stage(x[SWAP], u[SWAP], p[SWAP], a[SWAP], w[SWAP]), "svfsi", dt, rho, mu)
    grad = diag["gradient"]
    relative = diag["relative_velocity_at_q"]
    g = grad[:3].T @ grad[:3]
    advection = np.einsum("qi,ij,qj->q", relative, g, relative)
    sigma = np.mean(rho * np.sqrt((2 / dt)**2 + 36 * (mu / rho)**2 * np.sum(g**2) + advection) / np.trace(g))
    expected_new_term = np.zeros((4, 4))
    expected_new_term[:, :3] = diag["volume"] * diag["divergence"] * sigma * grad
    expected_change = expected_new_term - eon["grad_div"]

    eon_file = base_dir / f"{cell_id}.eon-face.txt"
    sv_file = base_dir / f"{cell_id}.svfsi.txt"
    candidate_file = candidate_dir / f"{cell_id}.candidate.txt"
    base_raw = rows(eon_file, cell_id, ids, "raw")
    sv_raw = rows(sv_file, cell_id, ids, "raw")
    new_raw = rows(candidate_file, cell_id, ids, "raw")
    raw_volume = rows(candidate_file, cell_id, ids, "raw_volume")
    actual_change = new_raw - base_raw
    checks = {
        "independent_new_grad_div_vs_svfsi": check(expected_new_term, sv["grad_div"][SWAP]),
        "full_residual_delta_vs_independent_grad_div": check(actual_change, expected_change),
        "volume_delta_vs_independent_grad_div": check(raw_volume - rows(eon_file, cell_id, ids, "raw_volume"),
                                                      expected_change),
    }
    for k in ("traction", "backflow"):
        a0 = rows(eon_file, cell_id, ids, k)
        a1 = rows(candidate_file, cell_id, ids, k)
        checks[k] = {"pass": bool(np.array_equal(a0, a1))}
    checks["continuity"] = {"pass": bool(np.array_equal(base_raw[:, 3], new_raw[:, 3]))}
    tangent_raw = rows(candidate_file, cell_id, ids, "raw_tangent_path")
    checks["residual_vs_tangent_primal"] = check(new_raw, tangent_raw)
    require(all(x["pass"] for x in checks.values()), f"{cell_id}: single-factor validation failed")
    return {
        "node_ids": ids, "checks": checks, "baseline_raw": base_raw, "svfsi_raw": sv_raw, "candidate_raw": new_raw,
        "expected_signed_change": expected_change, "candidate_minus_baseline": actual_change,
        "candidate_minus_baseline_minus_expected": actual_change - expected_change,
        "candidate_output_sha256": digest(candidate_file),
    }


def patch_comparison(cells, ids, owners):
    selected = [cells[str(c)] for c in ids]
    nodes = sorted({n for data in selected for n in data["node_ids"]})
    keys = ("baseline_raw", "svfsi_raw", "candidate_raw", "expected_signed_change", "candidate_minus_baseline")
    totals = {key: np.zeros((len(nodes), 4)) for key in keys}
    for cell in selected:
        index = np.searchsorted(nodes, cell["node_ids"])
        for name, total in totals.items():
            np.add.at(total, index, cell[name])
    defect = totals["candidate_minus_baseline"] - totals["expected_signed_change"]
    delta_before = totals["baseline_raw"] - totals["svfsi_raw"]
    delta_after = totals["candidate_raw"] - totals["svfsi_raw"]
    keep = np.ones((len(nodes), 4), dtype=bool)
    if owners is not None:
        keep = np.asarray([[v != "eliminated" for v in owners["nodes"][str(n)]["fluid_test_rows"]] for n in nodes])
    return {
        "lumen_element_ids": ids, "lumen_node_ids": nodes,
        "off_total_momentum_l2": np.linalg.norm(delta_before[:, :3]),
        "on_total_momentum_l2": np.linalg.norm(delta_after[:, :3]),
        "off_total_momentum_l2_projected": np.linalg.norm(np.where(keep, delta_before, 0)[:, :3]),
        "on_total_momentum_l2_projected": np.linalg.norm(np.where(keep, delta_after, 0)[:, :3]),
        "patch_delta_minus_target_max_abs": np.abs(defect).max(axis=0),
        "signed_total_difference_before": delta_before, "signed_total_difference_after": delta_after,
        "signed_delta_minus_target": defect,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("astra-root", "server-dir", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    capture = args.astra_root / "receipts/grad-div-hotspots"
    reference = load_json(capture / "summary.json")
    spatial_samples = load_json(args.server_dir / "772-vs-827/samples.json")["by_step"]
    results = {}
    for name, expected in reference["cases"].items():
        short = name == "1"
        step = int(name.split("-")[-1])
        real = args.astra_root / "real" / ("step1" if short else name)
        base_dir = args.astra_root / "receipts" / ("1-common" if short else f"{name}-common")
        require(digest(base_dir / "comparison.json") == expected["reference_receipt_sha256"], "Baseline capture SHA mismatch")
        manifest = load_json(real / "patch.json")
        cells = {}
        for cell in manifest["cells"]:
            cell_id = str(cell["cell_id"])
            fixture_name = f"sv_stage/{cell_id}.tet"
            require(digest(real / fixture_name) == manifest["fixture_sha256"][fixture_name],
                    f"{name}/{cell_id}: stage fixture hash mismatch")
            cells[cell_id] = inspect_cell(cell, real, base_dir, capture / name)
        require(len(cells) == expected["cells"], f"Coverage mismatch at {name}")
        if short:
            regions = {"inlet37": [int(c) for c in cells]}
            owners = load_json(args.server_dir / "owners-inlet37-step1.json")
        else:
            regions = {k: r["lumen_element_ids"] for k, r in spatial_samples[str(step)]["patches"].items()}
            owners = load_json(args.server_dir / f"owners-spatial-step{step}.json")
        by_region = {}
        for tag, ids in regions.items():
            result = patch_comparison(cells, ids, owners)
            other = expected["regions"][tag]
            for on_off in ("off", "on"):
                require(check(result[f"{on_off}_total_momentum_l2"], other[f"raw_{on_off}_momentum_l2"])["pass"],
                        f"{name}/{tag}: captured patch norm differs")
            by_region[tag] = result
        results[name] = {"cases": cells, "patches": by_region}
    max_defect = max(np.abs(data["candidate_minus_baseline_minus_expected"]).max()
                     for case in results.values() for data in case["cases"].values())
    receipt = {
        "schema": 1, "status": "PASS_SINGLE_FACTOR_ON_COMMON_STAGE",
        "evidence": "independent NumPy term change compared with saved local candidate off/on raw rows",
        "separate_trajectory_evidence": "see raw endpoint job receipt",
        "candidate_local_executable_sha256": reference["candidate_executable_sha256"],
        "astra_capture_summary_sha256": digest(capture / "summary.json"),
        "signed_delta_minus_grad_div_max_abs": max_defect, "cases": results,
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2, default=json_arrays, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
