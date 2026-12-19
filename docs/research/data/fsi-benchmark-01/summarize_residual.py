#!/usr/bin/env python3
"""Make the independent pipe_3D residual acceptance receipt from saved comparisons."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_residual_capture import CAPTURE_NAMES, check
from replay_residual import json_arrays, load_json
from spatial_velocity import digest, require


STEPS = (1, 8, 34, 80)
MODE_FILES = {"same_stage": "common", "native_stage_reconstruction": "native"}


def predicted_compatibility(case, dt):
    # Read EONSim stages and replace only the cell grad-div coefficient.
    ids = case["lumen_node_ids"]
    residual = np.zeros((len(ids), 4))
    coeffs = {}
    for cell_id, cell in case["tetrahedra"].items():
        element = cell["diagnostics_in_each_models_native_order"]["eonsim"]
        grad = np.asarray(element["gradient"])
        metric = grad[:3].T @ grad[:3]
        relative = np.asarray(element["relative_velocity_at_q"])
        advection = np.einsum("qi,ij,qj->q", relative, metric, relative)
        viscous = 36 * 0.04**2 * np.sum(metric**2)
        tau_c = np.sqrt((2 / dt)**2 + viscous + advection) / np.trace(metric)
        value = float(tau_c.mean())
        coeffs[cell_id] = value
        contribution = element["volume"] * value * element["divergence"] * grad
        index = np.searchsorted(ids, cell["node_ids"])
        np.add.at(residual[:, :3], index, contribution)
    target = case["assembled_terms"]["grad_div"]
    before = np.asarray(target["eonsim_minus_svfsi"])
    after = residual - np.asarray(target["svfsi"])
    return {"momentum_l2_before": np.linalg.norm(before[:, :3]), "momentum_l2_after": np.linalg.norm(after[:, :3]),
            "mean_tau_c_by_original_cell": coeffs, "signed_physical_grad_div_after": residual}


def one_patch(case, topology, owners, astra):
    ids = case["lumen_node_ids"]
    opts = topology["lumen_element_ids"]
    require(ids == astra["node_ids"] and opts == astra["cell_ids"], "Astra patch registration differs")
    require([owners["cells"][str(c)]["owner"] for c in opts] == astra["cell_owners"], "Patch cell ownership differs")
    active = np.array([[label != "eliminated" for label in owners["nodes"][str(n)]["fluid_test_rows"]] for n in ids])
    terms = case["assembled_terms"] | {"raw": case["assembled_total"]}
    details = {}
    for name, entry in terms.items():
        rv = np.asarray(entry["svfsi"])
        ev = np.asarray(entry["eonsim"])
        before, after = (np.where(mask, ev - rv, 0.0) for mask in (np.ones_like(active), active))
        label = CAPTURE_NAMES.get(name, name)
        pre = astra["pre_elimination"][label]
        post = astra["after_fluid_row_projection"].get(label)
        checks = [check(np.linalg.norm(before, axis=0), pre["nodal_l2_by_component"])]
        if post is not None:
            checks.append(check(np.linalg.norm(after, axis=0), post["nodal_l2_by_component"]))
        require(all(r["pass"] for r in checks), f"Regional projected differences do not agree for {name}")
        details[name] = {
            "momentum_l2": float(np.linalg.norm(before[:, :3])),
            "momentum_l2_projected": float(np.linalg.norm(after[:, :3])),
            "continuity_l2": float(np.linalg.norm(before[:, 3])),
            "component_l2": np.linalg.norm(before, axis=0),
            "component_l2_projected": np.linalg.norm(after, axis=0),
            "normalized_component_l2": entry["relative_l2_by_component"],
            "normalized_momentum_l2": float(np.linalg.norm(before[:, :3]) /
                                            max(np.linalg.norm(rv[:, :3]), np.linalg.norm(ev[:, :3])))
            if max(np.linalg.norm(rv[:, :3]), np.linalg.norm(ev[:, :3])) > 1e-14 else None,
        }
    return {
        "lumen_element_ids": opts, "lumen_node_ids": ids, "eonsim_cell_owners": astra["cell_owners"],
        "projected_fluid_test_rows": {n: owners["nodes"][str(n)]["fluid_test_rows"] for n in ids},
        "stage_reconstruction_defect": case["stage_reconstruction_max_abs_native_methods"],
        "terms": details,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("server-dir", "replay-dir", "audit-dir", "astra-regions", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    output = {}
    sha = {}
    closure = {"eonsim_momentum": 0, "eonsim_continuity": 0, "svfsi_momentum": 0, "svfsi_continuity": 0}
    cases = [*("constant", "affine", "moving"), *(f"spatial-{k}-{m}" for k in STEPS for m in MODE_FILES.values())]
    for name in cases:
        path = args.audit_dir / f"{name}.json"
        audit = load_json(path)
        require(audit["status"] == "PASS", f"{name} capture audit failed")
        sha[str(path.name)] = digest(path)
        for model, entry in audit["patch"].items():
            xyzc = entry["independent_minus_native_cell_sum_max_abs_by_component"]
            closure[f"{model}_momentum"] = max(closure[f"{model}_momentum"], max(xyzc[:3]))
            closure[f"{model}_continuity"] = max(closure[f"{model}_continuity"], xyzc[3])
    regions = load_json(args.astra_regions)
    samples_path = args.server_dir / "772-vs-827/samples.json"
    samples = load_json(samples_path)
    for step in STEPS:
        replay = args.replay_dir / f"replay-step{step}.json"
        src = load_json(replay)
        owners_path = args.server_dir / f"owners-spatial-step{step}.json"
        owners = load_json(owners_path)
        official = regions[str(step)]
        require(official["history_sha256"] == src["history_sha256"] == owners["history_sha256"]
                and official["owners_sha256"] == digest(owners_path), f"Ownership or history identity at step {step}")
        output[step] = {"independent_replay_sha256": digest(replay), "history_sha256": src["history_sha256"],
                        "owners_sha256": digest(owners_path), "patches": {}}
        for tag, patch in src["patches"].items():
            output[step]["patches"][tag] = {
                mode: one_patch(case, samples["by_step"][str(step)]["patches"][tag], owners,
                                official["regions"][tag][mode]) for mode, case in patch.items()
            }
            output[step]["patches"][tag]["predicted_same_stage_grad_div_replacement"] = predicted_compatibility(
                patch["same_stage"], src["dt"]
            )
    receipt = {
        "schema": 1,
        "evidence": "independent ALE volume and Tri3 residual reconstruction; original signed local capture checks",
        "sources": {"svfsi": "7bdb74cdd517310d6bf32c0bb7d42072aeac8658",
                    "eonsim": "926c8bae0cb66c1130a8bd296fc998d366a83d05",
                    "official_test": "c38514ff7d7128583ec530971080dd0fac8026bf"},
        "jobs_reused": [772, 796, 816, 827, 779, 780, 798, 828, 829],
        "model": {"independent_role": "GPT-6.2 Sol",
                  "reasoning_effort": "not exposed for this running agent", "requested_effort": "ultra"},
        "status": "PASS_INDEPENDENT_LOCAL_RECONSTRUCTION",
        "historical_distributed_assembly": "separate 32-rank post-reduction residual vector pending",
        "capture_checks": sha, "regional_cross_check": {"status": "PASS", "astra_sha256": digest(args.astra_regions)},
        "patch_max_abs_against_native_local_row_sum": closure, "sample_selection_sha256": digest(samples_path),
        "endpoint_replays": output,
    }
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(receipt, stream, indent=2, default=json_arrays, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
