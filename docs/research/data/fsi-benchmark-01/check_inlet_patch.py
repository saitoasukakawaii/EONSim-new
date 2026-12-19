#!/usr/bin/env python3
"""Check the server's direct svFSI assembly on the two-cell inlet patch."""
import argparse
import json
from pathlib import Path

import numpy as np

from check_residual_capture import check_independent_patch_vector
from replay_residual import json_arrays, load_json
from spatial_velocity import digest, require


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("native-patch-dir", "replay", "output"):
        parser.add_argument("--" + key, required=True, type=Path)
    args = parser.parse_args()
    root = args.native_patch_dir
    manifest = root / "patch-output.sha256"
    files = {}
    for line in manifest.read_text().splitlines():
        fingerprint, name = line.split(maxsplit=1)
        require(digest(root / name) == fingerprint, f"svFSI server patch hash mismatch: {name}")
        files[name] = fingerprint
    replay = load_json(args.replay)
    require(replay["step"] == 1, "First accepted step required")
    verdicts = {}
    for name, mode in (("common", "same_stage"), ("native", "native_stage_reconstruction")):
        case = replay["patches"]["inlet"][mode]
        nodes = case["lumen_node_ids"]
        terms = case["assembled_terms"]
        total = np.asarray(case["assembled_total"]["svfsi"])
        volume = sum(np.asarray(row["svfsi"]) for tag, row in terms.items() if tag not in ("traction", "backflow"))
        patch_dir = root / "patch-inlet-step1"
        stage = (patch_dir / f"{name}.input").read_text().splitlines()
        count = int(stage[0])
        ids, row = [], 1
        for _ in range(count):
            _, cell, faces, *_ = stage[row].split()
            ids.append(int(cell))
            row += 5 + int(faces)
        require(row == len(stage) and ids == case["lumen_element_ids"], "Server inlet patch input does not match")
        relpath = f"patch-inlet-step1/patch-{name}.txt"
        outcome = check_independent_patch_vector(root / relpath, nodes, total, volume)
        require(outcome["pass"] and outcome["sha256"] == files[relpath], "Direct inlet patch does not close")
        verdicts[mode] = outcome
    output = {"schema": 1, "status": "PASS_SVFSI_DIRECT_INLET_COMMOD_R", "source": "server diagnostic ELF",
              "independent_replay_sha256": digest(args.replay), "native_patch_receipt_sha256": digest(manifest),
              "verified_native_patch_files": len(files), "step": 1, "verdicts": verdicts}
    with args.output.open("x", encoding="utf-8") as stream:
        json.dump(output, stream, indent=2, default=json_arrays, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
