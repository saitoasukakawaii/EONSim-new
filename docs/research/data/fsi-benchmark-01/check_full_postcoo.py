#!/usr/bin/env python3
"""Verify saved full-SNES post-COO rows on the three-rank dual-domain control mesh."""
import argparse
from collections import defaultdict
import json
import math
from pathlib import Path

import numpy as np

from check_residual_capture import captured_tags, check, extract_fixture, rows
from replay_residual import load_json
from residual_terms import Stage, face_terms, volume_terms
from spatial_velocity import digest, require


def check_fluid(path, capture, ids):
    data, faces, dt, rho, mu, beta, pressure = extract_fixture(path, capture, ids)
    x = data[:, :3] + data[:, 3:6]
    u, p, a, w = data[:, 6:9], data[:, 9], data[:, 10:13], data[:, 13:16]
    terms, _ = volume_terms(Stage(x, u, p, a, w), "eonsim", dt, rho, mu)
    face = np.zeros((4, 4))
    for tag, local in faces:
        if tag == 1:
            result, _ = face_terms(x, u, w, local, "lumen_inlet", pressure, rho, beta)
            face += result["traction"] + result["backflow"]
    return sum(terms.values()), face


def verify_arm(directory, cases):
    posts = {}
    for path in sorted(directory.glob("*.postcoo")):
        (header,) = captured_tags(path, "POSTCOO")
        ver, step, attempt, call, accepted, rank, ranks, fingerprint, size, lo, hi, count = map(int, header)
        require(ver == 1 and ranks == 3 and size == cases["owners"] and
                (step, attempt, call, bool(accepted), str(fingerprint)) ==
                (cases["step"], cases["attempt"], cases["actual_call"], cases["final_evaluation"], cases["fingerprint"]),
                f"{path}: ambiguous solver evaluation identity")
        (selections,) = captured_tags(path, "SELECTION")
        require(sorted(map(int, selections)) == sorted(cases["selected_cells"]), f"{path}: selection differs")
        require(rank not in posts and [lo, hi] == cases["owner_layout"][str(rank)]["range"],
                f"{path}: owner interval differs")
        posts[rank] = (path, lo, hi, count)
    require(sorted(posts) == [0, 1, 2], "Missing MPI owner output")
    require([posts[r][1] for r in range(3)] == [0, posts[0][2], posts[1][2]]
            and posts[2][2] == cases["owners"], "Owner intervals do not partition vector")
    lookup = {row: rank for rank, (_, lo, hi, _) in posts.items() for row in range(lo, hi)}
    slots, selected = {}, defaultdict(list)
    fluid_checks = {}
    sources_by_row = defaultdict(set)
    remote = dropped = packed_count = 0
    for path in sorted(directory.glob("*.rows")):
        (header,) = captured_tags(path, "CAPTURE")
        ver, step, attempt, call, rank, cell, region, fingerprint = map(int, header)
        require(ver == 1 and (step, attempt, call, str(fingerprint)) ==
                (cases["step"], cases["attempt"], cases["actual_call"], cases["fingerprint"]),
                f"{path}: raw slot evaluation differs")
        for node, component, row, _, _, _, _, _, signed_value in captured_tags(path, "SLOT"):
            key = (rank, cell, int(node), int(component))
            require(key not in slots, f"{path}: repeated local test slot")
            slots[key] = int(row), float(signed_value)
        if region == 10:
            ids = [int(r[0]) for r in captured_tags(path, "X")]
            volume, boundary = check_fluid(path.with_suffix(".tet"), cell, ids)
            raw_volume = rows(path, cell, ids, "raw_volume")
            raw_physical = np.array([[slots[rank, cell, node, c][1] for c in range(4)] for node in ids])
            fluid_checks[cell] = {"volume": check(volume, raw_volume), "volume_plus_boundary": check(volume + boundary, raw_physical)}
    packed_keys = set()
    for rank, (path, _, _, count) in posts.items():
        seen = set()
        for cell, node, c, local_slot, coo_slot, test, row, owner, original, packed in captured_tags(path, "PACK"):
            cell, node, c, coo_slot, test, row, owner = map(int, (cell, node, c, coo_slot, test, row, owner))
            key = rank, cell, node, c
            require(coo_slot not in seen and 0 <= coo_slot < count and key not in packed_keys, "Invalid COO packing order")
            seen.add(coo_slot)
            packed_keys.add(key)
            require(slots[key] == (test, float(original)) and row == test and float(original) == float(packed),
                    f"{path}: independent slot and actual pack differ")
            packed_count += 1
            if row < 0:
                require(owner == -1, "Dropped COO row has an owner")
                dropped += 1
            else:
                require(lookup[row] == owner, "COO owner does not match its interval")
                selected[row].append(float(packed))
                sources_by_row[row].add(rank)
                remote += int(owner != rank)
    require(set(slots) == packed_keys and {key[1] for key in slots} == set(cases["selected_cells"]),
            "Incomplete physical SLOT or PACK set")
    maximum = {"full_minus_complement_vs_coo": 0.0, "coo_vs_fsum": 0.0, "add_vs_fsum": 0.0}
    for rank, (path, lo, hi, _) in posts.items():
        entries = captured_tags(path, "OWNER")
        require([int(x[0]) for x in entries] == list(range(lo, hi)), "Actual Vec owner rows are incomplete")
        for row, full, complement, isolated, patch, added, absolute, count, reported_tol, *_ in entries:
            row = int(row)
            full, complement, isolated, patch, added, absolute, count, reported_tol = map(
                float, (full, complement, isolated, patch, added, absolute, count, reported_tol)
            )
            allowed = 32 * np.finfo(float).eps * max(1.0, count) * absolute
            require(allowed == reported_tol and full - complement == isolated, "Captured owner subtraction is inconsistent")
            nominal = math.fsum(selected[row])
            defects = {"full_minus_complement_vs_coo": abs(isolated - patch),
                       "coo_vs_fsum": abs(patch - nominal), "add_vs_fsum": abs(added - nominal)}
            for name, value in defects.items():
                maximum[name] = max(maximum[name], value)
                require(value <= allowed, f"{directory.name}/{rank}/{row}: {name} exceeds original tolerance")
    require(all(subcheck["pass"] for result in fluid_checks.values() for subcheck in result.values()),
            "Independent fluid cell stage reconstruction differs")
    return {
        "status": "PASS", "step": cases["step"], "call": cases["actual_call"],
        "accepted_final_evaluation": cases["final_evaluation"], "owner_rows": len(lookup), "selected_slots": packed_count,
        "dropped_slots": dropped, "remote_slots": remote, "max_original_tolerance_defects": maximum,
        "rows_with_multiple_source_ranks": sum(len(r) > 1 for r in sources_by_row.values()),
        "independent_fluid_cells": fluid_checks,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--receipts", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    summary_path = args.receipts / "summary.json"
    summary = load_json(summary_path)
    for name, sha in summary["inputs_sha256"].items():
        require(digest(args.receipts / "inputs" / name) == sha, f"Small mesh input hash mismatch: {name}")
    report = {}
    for name, case in summary["arms"].items():
        directory = args.receipts / name
        if not any(directory.glob("*.postcoo")):
            continue
        for relative, sha in case["evidence_sha256"].items():
            require(digest(directory / relative) == sha, f"Raw hash mismatch for {name}/{relative}")
        report[name] = verify_arm(directory, case)
    require({"accepted3", "shared3", "trial3"} <= report.keys(), "Required captured arms missing")
    verdict = {"schema": 1, "status": "PASS_FULL_SNES_POSTCOO_DUAL_DOMAIN_SMALL_MESH",
               "scope": "three-rank Windows small dual-domain case; selected fluid, ALE and structural SLOT routing",
               "formula_scope": "independent fluid volume/face; ALE and solid accepted as captured raw SLOT only",
               "astra_summary_sha256": digest(summary_path), "arms": report}
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(verdict, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
