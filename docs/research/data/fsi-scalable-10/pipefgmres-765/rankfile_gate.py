"""Apply the archived C409 gate with the one verified common MPI placement."""
import importlib.util
import json
import os
from pathlib import Path
import sys

from numa_placement import CORES, ORIGINAL_LAUNCHER, RANKFILE_MCA, file_sha256, load_placement, require

ORIGINAL_GATE = Path("/home/shuoxing/workspace/fsi-scalable-08-runs/analysis-d5fdcb6/docs/research/data/fsi-scalable-08/frozen_gate.py")
ORIGINAL_GATE_SHA256 = "c08d117c8a62240295482935c226f203bfeb1167c3fd2dd976af329965c400ff"


def main():
    require(file_sha256(ORIGINAL_GATE) == ORIGINAL_GATE_SHA256, "Original frozen gate SHA256 differs")
    capture_file = Path(sys.argv[1]).resolve(strict=True)
    cap = json.loads(capture_file.read_text())
    placement = load_placement(capture_file.parent.parent)
    delta = json.loads((capture_file.parent / "command-delta.json").read_text())
    require(cap["case"] == "C409" and cap["affinity"] == CORES
            and cap["command"][:7] == delta["actual_mpi_launcher"] == placement["mpi_launcher"]
            and os.environ.get(RANKFILE_MCA) == "1", "Capture does not use the qualified rankfile")
    spec = importlib.util.spec_from_file_location("original_frozen_gate", ORIGINAL_GATE)
    gate = importlib.util.module_from_spec(spec)
    sys.path.insert(0, str(ORIGINAL_GATE.parent))
    spec.loader.exec_module(gate)
    original_recipe = gate.recipe

    def placed_recipe(case):
        launcher, options, snapshot, partition, pins = original_recipe(case)
        require(case == "C409" and launcher == ORIGINAL_LAUNCHER, "Original frozen launcher recipe differs")
        return placement["mpi_launcher"], options, snapshot, partition, pins

    gate.recipe = placed_recipe
    return gate.main()


if __name__ == "__main__":
    sys.exit(main())
