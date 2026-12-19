"""Two-rank replay on a tiny constrained FSI mesh, including the real PETSc viewers."""

import argparse
import csv
import json
import shutil
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "cases/fsi"))
sys.path.insert(0, str(ROOT / "scripts"))
from generate_domains import generate
import pipe3d_frozen_capture as frozen


def run(args, cwd):
    result = subprocess.run([str(arg) for arg in args], cwd=cwd, stdout=subprocess.PIPE,
                            stderr=subprocess.STDOUT, text=True, timeout=100)
    if result.returncode:
        raise RuntimeError(result.stdout)
    return result.stdout


def verify(exe, replay_exe, mpiexec, work):
    case = generate(work)
    cfg = json.loads(case.read_text())
    cfg["fsi"]["steps"] = 1
    case.write_text(json.dumps(cfg))
    part = work / "part2"
    run([exe, "-case", case, "-prepare", part, "-parts", "2"], work)
    capture = work / "capture"
    frozen.capture(exe, case, part, capture, 2, mpiexec)
    # Repeat the same direct solve without identity instrumentation.
    reference = work / "reference"
    reference.mkdir()
    argv = json.loads((capture / "capture-finish.json").read_text())["argv"]
    for opt in ("-linear_capture_only", "-linear_protocol_hash"):
        i = argv.index(opt)
        del argv[i:i+2]
    argv[argv.index("-output")+1] = str(reference / "pipe.vtu")
    run(argv, reference)
    for name in frozen.STREAMS.values():
        assert frozen.digest(reference / name) == frozen.digest(capture / name), name
    snap = work / "selected"
    count = len(frozen.objects(capture / "operators.petsc", True))
    if count < 2:
        raise ValueError("expected two or more corrections to exercise stream selection")
    frozen.extract(capture, snap, 1, 2)
    metadata = json.loads((snap / "capture.json").read_text())
    assert metadata["ordinal"] == 2 and metadata["total_corrections"] == count
    assert metadata["objects"]["operator.petsc"]["offset"] > 0
    dense = []
    for approx in ("diagonal", "nodal"):
        out = work / approx
        frozen.replay(replay_exe, snap, part, out, approx, mpiexec)
        receipt = json.loads((out / "arm-receipt.json").read_text())
        assert receipt["capture_sha256"] == frozen.digest(snap / "capture.json")
        assert receipt["ordinal"] == 2 and receipt["attempt"] == 1
        assert all(frozen.digest(out / name) == value for name, value in receipt["output_sha256"].items())
        metrics = json.loads((out / "metrics.json").read_text())
        assert metrics["approx"] == approx and metrics["outer_pc_apply_calls"] > 0
        assert sum(metrics["probe_velocity_calls"]) == 3
        assert sum(metrics["outer_velocity_calls"]) >= metrics["outer_pc_apply_calls"]
        assert (out / "tree.txt").stat().st_size > 0 and (out / "petsc-profile.txt").stat().st_size > 0
        mapping = []
        for path in sorted(out.glob("rows-*.csv")):
            with path.open() as source:
                mapping.extend(csv.DictReader(source))
        assert sorted(int(row["root"]) for row in mapping) == list(range(metadata["rows"]))
        pressure = [row for row in mapping if row["block"] == "pressure"]
        assert sorted(int(row["subrow"]) for row in pressure) == list(range(len(pressure)))
        assert any(int(row["interface"]) for row in pressure)
        for name in ("dense1", "dense2", "interface"):
            for suffix in ("x", "Sx", "Px"):
                span, = frozen.objects(out / f"{name}-{suffix}.petsc", False)
                assert span[2] == len(pressure)
        dense.append((out / "dense1-x.petsc").read_bytes())
    assert dense[0] == dense[1]
    try:
        frozen.accepted_solves("step_retry=1\n" + (capture / "solver.stdout").read_text(), metadata["start_sha256"])
    except ValueError as error:
        assert "step_retry" in str(error)
    else:
        raise AssertionError("retry before first correction was accepted")
    lines = (capture / "solver.stdout").read_text().splitlines()
    row = next(i for i, line in enumerate(lines) if line.startswith("linear_residual "))
    for k in ("norm", "rhs_norm"):
        malformed = lines.copy()
        malformed[row] = " ".join(k + "=nan" if token.startswith(k + "=") else token
                                  for token in malformed[row].split())
        try:
            frozen.accepted_solves("\n".join(malformed), metadata["start_sha256"])
        except ValueError as error:
            assert "invalid residual norm" in str(error)
        else:
            raise AssertionError(f"non-finite {k} accepted")
    foreign = work / "foreign"
    shutil.copytree(part, foreign)
    with (foreign / "manifest.yaml").open("a") as dest:
        dest.write("\n# same dimensions, different file bytes\n")
    try:
        frozen.replay(replay_exe, snap, foreign, work / "wrong", "diagonal", mpiexec)
    except ValueError as error:
        assert "partition" in str(error)
    else:
        raise AssertionError("foreign partition was accepted")
    assert not (work / "wrong").exists()
    # A later truncated object invalidates the ordinal join even if the first exists.
    stream = capture / "rhs-stream.petsc"
    with stream.open("rb+") as source:
        source.truncate(stream.stat().st_size-1)
    try:
        frozen.extract(capture, work / "partial", 1, 1)
    except ValueError as error:
        assert "receipt or files differ" in str(error)
    else:
        raise AssertionError("truncated stream was accepted")
    assert not (work / "partial").exists()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("exe", type=Path)
    parser.add_argument("replay", type=Path)
    parser.add_argument("mpiexec")
    args = parser.parse_args()
    with TemporaryDirectory() as folder:
        verify(args.exe.resolve(), args.replay.resolve(), args.mpiexec, Path(folder))
