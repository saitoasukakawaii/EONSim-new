"""Recheck job 862 step 1 using the independently archived map and partition."""
import argparse
import csv
import json
import sys
from pathlib import Path

import h5py
import numpy as np

ROOT = Path(__file__).resolve().parents[4]
sys.path[:0] = [str(ROOT), str(ROOT / "scripts/workflow")]
from fsi_pipe_audit import check_reduced, read_partition
from fsi_external import Artifacts
from fsi_evidence import require, sha256
from scripts.workflow.common import input_digest


def replay(root, part, rowmap):
    expected = json.loads(Path(__file__).with_name("originals.json").read_text(encoding="utf8"))["862-reduced"]
    require(sha256(rowmap / "arm-receipt.json") == expected["map_sha256"], "changed map receipt")
    require(input_digest(part) == expected["partition_tree"] and part.name == "part32", "changed partition")
    receipt = json.loads((rowmap / "arm-receipt.json").read_text())
    index = root / "archive.sha256"
    require(sha256(index) == expected["manifest_sha256"], "changed archive")
    roster = {k.removeprefix("./"): v for v, k in
              (line.split(maxsplit=1) for line in index.read_text().splitlines())}
    raw = Artifacts(root, roster)
    assets = Artifacts(part.parent, {"part32/" + k: v for k, v in receipt["partition_sha256"].items()})
    partitions = read_partition(assets, "part32", 32, 53297)
    free = np.full((53297, 10), -2, dtype=int)
    saved = []
    physical = np.full((53297, 10), np.nan)
    gen = "checkpoint/generation_1796714513097275039"
    stamp = raw.file(gen + "/manifest").read_text().split()
    require(stamp[:3] == ["EONSim_checkpoint_v3", "32", "1"], "unexpected checkpoint")
    for rank, (ids, owners) in enumerate(partitions):
        own = owners == rank
        f = rowmap / f"slots-{rank}.csv"
        require(receipt["output_sha256"][f.name] == sha256(f), "changed slot map")
        with f.open() as stream:
            for row in csv.DictReader(stream):
                free[int(row["entity"]) - 1, int(row["slot"])] = int(row["root"])
        with h5py.File(raw.file(gen + f"/state_rank{rank}.h5")) as h:
            saved.append(h["reduced"][:])
            physical[ids[own]] = h["physical"][:].reshape(-1, 10)[own]
    require(np.isfinite(physical).all(), "incomplete physical state")
    check_reduced(partitions, free, physical, saved, 288326)
    assets.recheck()
    raw.recheck()
    return dict(job=862, step=1, ranks=32, rows=288326, local_values=sum(len(x) for x in saved),
                status="PASS", scope="checkpoint reduced endpoint and ghosts",
                manifest_sha256=sha256(index), map_sha256=sha256(rowmap / "arm-receipt.json"),
                partition_tree=input_digest(part))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("archive862", "part32", "map823"):
        parser.add_argument(key, type=Path)
    args = parser.parse_args()
    print(json.dumps(replay(args.archive862, args.part32, args.map823), indent=2))
