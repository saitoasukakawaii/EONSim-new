#!/usr/bin/env python3
"""Compact the official full-window audit and compare three native time levels."""

import argparse
import hashlib
import json
import math
import re
import shlex
from collections import Counter
from pathlib import Path

import verify_pipe3d_endpoints as native


FIELD_LAYOUT = {
    "fluid_velocity": ("lumen", "velocity"),
    "pressure": ("lumen", "pressure"),
    "wall_velocity": ("wall", "velocity"),
    "wall_displacement": ("wall", "displacement"),
    "ale_displacement": ("lumen", "mesh_displacement"),
    "interface_displacement": ("wall", "displacement"),
}
ALIASES = {"pressure": "fluid_pressure", "interface_displacement": "interface_motion"}
STEM = "eonsim_pipe3d"
H = 1e-4


def read_json(path):
    return json.loads(path.read_bytes())


def save(path, data):
    path.write_text(json.dumps(data, ensure_ascii=False, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def compact_inputs(inputs):
    files = Counter()
    ranks = 0
    for path in inputs:
        files[Path(path).suffix] += 1
        ranks += "_rank" in path and path.endswith(".vtu")
    payload = json.dumps(inputs, sort_keys=True, separators=(",", ":"), ensure_ascii=True).encode()
    return {"file_count": len(inputs), "by_suffix": dict(files), "rank_vtu_files": ranks,
            "manifest_sha256": sha(payload),
            "manifest_serialization": "sort_keys=True,separators=(',',':'),ensure_ascii=True,UTF8"}


def compare(reference, candidate, integrals):
    result = {}
    for field, (domain, key) in FIELD_LAYOUT.items():
        cells, weights = integrals[field]
        norms = native.error_norms(reference[domain][key], candidate[domain][key], cells, weights)
        result[field] = {key: norms[key] for key in ("absolute_rms", "relative_l2", "absolute_l2")}
    return result


def adjacent_order(coarse_pair, fine_pair):
    orders = {}
    for field in FIELD_LAYOUT:
        num, den = (pair[field]["absolute_l2"] for pair in (coarse_pair, fine_pair))
        orders[field] = {"adjacent_difference_ratio": num / den if den else None,
                         "observed_order_indicator": math.log2(num / den) if num and den else None}
    return orders


def normalized_deck(text, keys):
    for key in keys:
        text, count = re.subn(rf"(?m)^{re.escape(key)}[^\r\n]*", key + "<time-grid>", text)
        native.check(count == 1, f"missing or duplicate time-grid setting {key}")
    return text


def sv_setup(inputs, run, expect_job, step_size, total):
    root = run.parents[3]
    check = native.check
    dt, rho, history = native.parse_sv_history(inputs, run, run.parent)
    check(dt == step_size and rho == 0.5 and len(history) == total, f"{run}: wrong time grid")
    check(inputs.read(root / "run.exit").strip() == b"0", f"{run}: svFSI failed")
    check(int(inputs.read(root / "job.id")) == expect_job, f"{run}: wrong Slurm job")
    check(set(history) == set(range(1, total + 1)), f"{run}: incomplete solver history")
    check(all(set(row) == {"FS", "MS"} and any(block["saved_vtu"] for block in row.values())
              for row in history.values()), f"{run}: incomplete solver output announcements")
    for pattern, stem in (("result_*.vtu", "result_"), ("stFile_[0-9]*.bin", "stFile_")):
        check({p.stem for p in run.glob(pattern)} == {f"{stem}{i:03d}" for i in history},
              f"{run}: output index mismatch for {pattern}")
    deck = inputs.read(run.parent / "svFSI.inp")
    f = root / "solver.sha256"
    if f.is_file():
        elf_record = inputs.read(f).decode().split()[0]
    else:
        elf_log = inputs.read(root / "elf.log").decode()
        match = re.search(r"(?m)^([0-9a-f]{64}) +[^\n]*?/svFSI\s*$", elf_log)
        elf_record = match[1] if match else None
    return {
        "job": expect_job, "directory": str(run), "dt": dt, "native_endpoint_roster": len(history),
        "raw_deck_sha256": sha(deck),
        "deck_with_time_grid_masked_sha256": sha(normalized_deck(
            deck.decode(), ["Number of time steps:", "Time step size:"]).encode()),
        "elf": elf_record, "solver_source": inputs.read(root / "solver.commit").decode().strip(),
        "mesh_source": inputs.read(root / "input.commit").decode().strip(),
    }


def eon_setup(inputs, run, total, dt):
    check = native.check
    check(inputs.read(run / "run.exit").strip() == b"0", f"{run}: EONSim failed")
    history = native.parse_eon_history(inputs, run, STEM)
    steps = set(range(1, total + 1))
    check(set(history) == steps, f"{run}: unexpected endpoint count")
    files = {name: native.pvd_series(inputs, run / f"{STEM}{suffix}.pvd")
             for name, suffix in (("lumen", ""), ("wall", "_solid"))}
    for name, series in files.items():
        check(set(series) == steps, f"{run}: {name} incomplete PVD")
        for k, (time, path) in series.items():
            row = history[k]
            check(abs(time - k * dt) <= 1e-14 and abs(row["time"] - time) <= 1e-14
                  and abs(row["accepted_dt"] - dt) <= 1e-14 and row["time_order"] == 2,
                  f"{path}: endpoint time or accepted step")
            check(abs(row["evaluation_time"] - (row["time"] - row["accepted_dt"] / 3)) <= 1e-14
                  and min(row["endpoint_min_fluid_j"], row["endpoint_min_solid_j"]) > 0,
                  f"{path}: stage time or accepted endpoint quality")
            pieces = inputs.xml(path).findall(".//PUnstructuredGrid/Piece")
            sources = {part.attrib["Source"] for part in pieces}
            check(len(pieces) == len(sources) == 32 and all((path.parent / f).is_file() for f in sources),
                  f"{path}: missing VTU piece")
    deck = inputs.read(run / f"official_pipe3d_comparison.yaml")
    command = shlex.split(inputs.read(run / "launch-command.txt").decode())
    stop = command.index("-stop_after")
    check(int(command[stop + 1]) == total, f"{run}: stop count")
    provenance = {"directory": str(run), "dt": dt, "native_endpoint_roster": total,
                  "verified_declared_rank_vtu_files": total * 64,
                  "field_acceptance_count": total * 4, "raw_deck_sha256": sha(deck),
                  "deck_with_time_grid_masked_sha256": sha(normalized_deck(
                      deck.decode(), ["  dt:", "  steps:"]).encode()),
                  "launch_with_stop_masked": command[:stop + 1] + command[stop + 2:],
                  "elf": inputs.read(run / "elf-check.log").decode().split()[0],
                  "partition_check_sha256": sha(inputs.read(run / "partition-check.log"))}
    return files, provenance


def refine(args):
    inputs = native.Inputs()
    mesh, _, _, triangles, area = native.load_mesh(inputs, args.official_case)
    integrals = {field: (mesh[domain]["cells"], mesh[domain]["weights"])
                 for field, (domain, _) in FIELD_LAYOUT.items()}
    integrals["interface_displacement"] = triangles, area
    sv_paths = dict(zip(("official", "h", "h2", "h4"), args.sv, strict=True))
    stride = {"official": 1, "h": 1, "h2": 2, "h4": 4}
    sv = {k: sv_setup(inputs, run, job, H / stride[k], 80 * stride[k])
          for (k, run), job in zip(sv_paths.items(), (772, 779, 780, 798), strict=True)}
    check = native.check
    for keys, labels in ((("deck_with_time_grid_masked_sha256", "elf"), ("h", "h2", "h4")),
                         (("solver_source", "mesh_source"), tuple(sv))):
        for key in keys:
            check(sv[labels[0]][key] and all(sv[k][key] == sv[labels[0]][key] for k in labels),
                  f"svFSI comparability failed for {key}")
    eon_paths = dict(zip(("h", "h2", "h4"), args.eon, strict=True)) if args.eon else {}
    eon_files, eon = {}, {}
    for k, run in eon_paths.items():
        eon_files[k], eon[k] = eon_setup(inputs, run, 8 * stride[k], H / stride[k])
    if eon:
        for key in ("deck_with_time_grid_masked_sha256", "launch_with_stop_masked", "elf", "partition_check_sha256"):
            check(all(p[key] == eon["h"][key] for p in eon.values()), f"EONSim comparability failed for {key}")
    endpoints = []
    for step in range(1, 9):
        time = step * H
        ref, new, indices, restart_times = {}, {}, {}, {}
        for k, run in sv_paths.items():
            n = stride[k] * step
            file = run / f"result_{n:03d}.vtu"
            ref[k] = native.sv_snapshot(inputs, file, mesh)
            clock, ranks, _ = native.sv_restart(inputs, run / f"stFile_{n:03d}.bin", n)
            check(ranks == 32 and abs(clock - time) <= 1e-14, f"{file}: wrong restart time")
            indices[k], restart_times[k] = n, clock
        sv_coarse = compare(ref["h2"], ref["h"], integrals)
        sv_fine = compare(ref["h4"], ref["h2"], integrals)
        row = {"step": step, "time": time, "sv_native_steps": indices, "sv_restart_times": restart_times,
               "official_772_to_tight_779": compare(ref["official"], ref["h"], integrals),
               "sv_h_to_h2": sv_coarse, "sv_h2_to_h4": sv_fine, "sv_adjacency": adjacent_order(sv_coarse, sv_fine)}
        for k, files in eon_files.items():
            n = stride[k] * step
            new[k] = {name: native.eon_snapshot(inputs, series[n][1], name, mesh[name])
                      for name, series in files.items()}
        if new:
            coarser = compare(new["h2"], new["h"], integrals)
            finer = compare(new["h4"], new["h2"], integrals)
            row.update(eon_native_steps={k: stride[k] * step for k in eon},
                       eon_h_to_h2=coarser, eon_h2_to_h4=finer, eon_adjacency=adjacent_order(coarser, finer),
                       matched_time_grid_eon_vs_sv={k: compare(ref[k], new[k], integrals) for k in eon})
        endpoints.append(row)
    save(args.output, {"svfsi": sv, "eonsim": eon, "common_endpoints": endpoints,
                       "raw_receipt": compact_inputs(inputs.fingerprints)})


def full(args):
    candidate, base = read_json(args.native_receipt), read_json(args.baseline_796)
    check = native.check
    records = candidate["endpoints"]
    check(len(records) == 80 and base["inputs"]["candidate"]["run_id"] == "node01-slurm-796",
          "expected the full official candidate and 796 comparison")
    coverage = compact_inputs(candidate["inputs"])
    check(coverage["rank_vtu_files"] == 5120 and coverage["by_suffix"][".pvtu"] == 160,
          "full candidate is missing volume files")
    rows, counts = [], {field: Counter() for field in FIELD_LAYOUT}
    best, worst, peak = {}, {}, {}
    previous = correction = 0.0
    for j, row in enumerate(records, 1):
        hist = row["eon_reported_history"]
        actual_dt = min(H, 80 * H - previous)
        emit_time = previous + actual_dt
        check(j == row["sv_step"] == row["eon_step"], "wrong full-window step index")
        check(hist["accepted_dt"] == actual_dt and hist["time"] == emit_time and hist["time_order"] == 2,
              f"step {j}: invalid compensated endpoint")
        increment = actual_dt - correction
        updated = previous + increment
        correction = (updated - previous) - increment
        previous = updated
        check(abs(row["time"] - base["times"][j - 1]) <= 1e-14, f"step {j}: mismatched baseline time")
        relative = {}
        for field, cur in row["fields"].items():
            prior = base["fields"][ALIASES.get(field, field)]["series"][j - 1]
            check(math.isclose(cur["reference_l2"], prior["reference_l2"], rel_tol=2e-12),
                  f"step {j}: mismatched baseline reference norm for {field}")
            delta = 100 * (1 - cur["absolute_rms"] / prior["rms"])
            label = "unchanged" if math.isclose(cur["absolute_rms"], prior["rms"], rel_tol=2e-12) else (
                "improved" if delta > 0 else "regressed")
            counts[field][label] += 1
            relative[field] = {"rms": cur["absolute_rms"], "relative_l2": cur["relative_l2"],
                               "796_rms": prior["rms"], "796_relative_l2": prior["relative_l2"],
                               "error_reduction_percent": delta, "verdict": label}
            best[field] = max(best.get(field, (-math.inf, 0)), (delta, j))
            worst[field] = min(worst.get(field, (math.inf, 0)), (delta, j))
            peak[field] = max(peak.get(field, (-math.inf, 0)), (cur["relative_l2"], j))
        rows.append({"step": j, "endpoint": hist["time"], "fields": relative,
                     "endpoint_min_j": {label: {domain: metrics["min"] for domain, metrics in values.items()}
                                        for label, values in row["jacobian"].items()},
                     "candidate_interface_motion": row["interface"]["eonsim"]["interface_all"],
                     "reported_field_rms_over_limit": {name: metrics["rms"] / metrics["limit"]
                                                       for name, metrics in hist["field_residual"].items()}})
    end = records[-1]
    save(args.output, {"baseline_796_summary_sha256": sha(args.baseline_796.read_bytes()),
                       "candidate_accepted_steps": len(records), "candidate_fields_accepted": len(records) * 4,
                       "end_time": end["eon_reported_history"]["time"],
                       "last_accepted_dt": end["eon_reported_history"]["accepted_dt"],
                       "counts_by_field": counts, "best_reduction_percent_and_step": best,
                       "worst_reduction_percent_and_step": worst, "peak_relative_l2_and_step": peak,
                       "endpoint_details": {key: end[key] for key in (
                           "eon_reported_history", "sv_reported_residual", "jacobian", "interface")},
                       "all_endpoints": rows, "raw_receipt": coverage})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_subparsers(dest="mode", required=True)
    short = modes.add_parser("refine")
    short.add_argument("--official-case", type=Path, required=True)
    short.add_argument("--sv", type=Path, nargs=4, required=True, metavar=("772", "779", "780", "798"))
    short.add_argument("--eon", type=Path, nargs=3, metavar=("H", "H2", "H4"))
    short.add_argument("--output", type=Path, required=True)
    long = modes.add_parser("full")
    long.add_argument("--native-receipt", type=Path, required=True)
    long.add_argument("--baseline-796", type=Path, required=True)
    long.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    (refine if args.mode == "refine" else full)(args)


if __name__ == "__main__":
    main()
