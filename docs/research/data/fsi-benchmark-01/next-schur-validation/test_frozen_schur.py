"""Exercise the audit CLI against a small synthetic capture, never a benchmark receipt."""

import csv
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import sys
import tempfile
import unittest

import numpy as np
import yaml


HERE = Path(__file__).resolve().parent


def encode_vec(x):
    return struct.pack(">2i", 1211214, len(x)) + np.asarray(x, dtype=">f8").tobytes()


def encode_mat(a):
    rows, cols = np.nonzero(a)
    lengths = np.bincount(rows, minlength=a.shape[0]).astype(">i4")
    return (struct.pack(">4i", 1211216, *a.shape, len(cols)) + lengths.tobytes()
            + cols.astype(">i4").tobytes() + a[rows, cols].astype(">f8").tobytes())


def csv_file(path, header, rows):
    with path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.writer(file)
        writer.writerow(header.split(","))
        writer.writerows(rows)


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def fixture(base):
    domains = {
        "fluid_interface": 2, "solid_interface": 12, "mesh_interface_overrides_constraints": True,
        "fluid_constraints": [{"tag": 1, "components": [0, 1]}],
        "mesh_constraints": [{"tag": 1, "components": [0, 1, 2]}],
        "solid_constraints": [{"tag": 13, "components": [2]}],
    }
    case = base / "official_pipe3d_comparison.yaml"
    case.write_text(yaml.safe_dump({"fsi": {"body": "elastic", "domains": domains}}))
    groups = {
        100: [2, 3],
        200: [0, 1, 2, 3, 4, 5, 6],
        300: [3, 7, 8],
        400: [7, 8, 9],
    }
    metadata = {100: (0, 1, 0, "1"), 200: (0, 1, 0, ""),
                300: (1, 1, 1, "13"), 400: (1, 0, 1, "")}
    row_numbers = {}
    leaf_indices = {key: [] for key in ("velocity", "pressure", "solid", "mesh")}
    row_records = {0: [], 1: []}
    slot_records = {0: [], 1: []}
    for entity, active in groups.items():
        rank, fluid, solid, tags = metadata[entity]
        for slot in active:
            root = len(row_numbers)
            row_numbers[entity, slot] = root
            if slot <= 2:
                block, domain, quantity, component = "velocity", 0, 0, slot
            elif slot == 3:
                block, domain, quantity, component = "pressure", 0, 1, 0
            elif slot <= 6:
                block, domain, quantity, component = "mesh", 2, 2, slot - 4
            else:
                block, domain, quantity, component = "solid", 1, 0, slot - 7
            row_records[rank].append([root, block, len(leaf_indices[block]), entity,
                                      domain, quantity, 0, component, 0, 1, fluid * solid])
            leaf_indices[block].append(root)
        for slot in range(10):
            master = 7 + slot % 4 if entity == 300 and slot in (0, 1, 2, 4, 5, 6) else slot
            root = row_numbers.get((entity, master), -1)
            slot_records[rank].append([entity, slot, root, fluid * solid, fluid, solid, tags])

    rng = np.random.default_rng(101)
    size = len(row_numbers)
    j = 6 * np.eye(size) + rng.normal(scale=0.15, size=(size, size))
    rhs = rng.normal(size=size)
    direct = np.linalg.solve(j, rhs)
    encoded = {"operator.petsc": encode_mat(j), "rhs.petsc": encode_vec(rhs),
               "direct.petsc": encode_vec(direct)}
    for name, data in encoded.items():
        (base / name).write_bytes(data)
    (base / "operators.petsc").write_bytes(encode_mat(2 * j) + encoded["operator.petsc"])
    (base / "rhs-stream.petsc").write_bytes(encode_vec(2 * rhs) + encoded["rhs.petsc"])
    (base / "direct-stream.petsc").write_bytes(encode_vec(direct) + encoded["direct.petsc"])
    linear = f"linear_residual solve=2 norm={np.linalg.norm(j @ direct - rhs)} rhs_norm={np.linalg.norm(rhs)}"
    solver = f"solver_report ranks=2 dofs={size}"
    accepted = "fsi_step=1 time=0.0001"
    (base / "solver.stdout").write_text("linear_residual solve=1 norm=0\n"
                                      + "\n".join((linear, solver, accepted)) + "\n")
    (base / "run.exit").write_text("0\n")
    partition = base / "partition"
    partition.mkdir()
    (partition / "part").write_text("synthetic\n")
    capture = {
        "schema": 1, "step": 1, "correction": 2, "ordinal": 2,
        "accepted_line": accepted, "solver_line": solver, "linear_line": linear,
        "sha256": {path.name: digest(path) for path in base.iterdir() if path.is_file()},
        "partition_sha256": {"part": digest(partition / "part")},
    }
    (base / "capture.json").write_text(json.dumps(capture))

    u, p = leaf_indices["velocity"], leaf_indices["pressure"]
    a, b = j[np.ix_(u, u)], j[np.ix_(u, p)]
    c, d = j[np.ix_(p, u)], j[np.ix_(p, p)]
    for arm in ("diagonal", "nodal"):
        directory = base / arm
        directory.mkdir()
        for rank in range(2):
            csv_file(directory / f"rows-{rank}.csv",
                     "root,block,subrow,entity,domain,quantity,kind,component,mode,space,interface",
                     row_records[rank])
            csv_file(directory / f"slots-{rank}.csv", "entity,slot,root,interface,fluid,solid,tags",
                     slot_records[rank])
        h = np.diag(1 / np.diag(a))
        if arm == "nodal":
            h[1:, 1:] = np.linalg.solve(a[1:, 1:], np.eye(3))
        preconditioner = d - c @ h @ b
        (directory / "pressure-P.petsc").write_bytes(encode_mat(preconditioner))
        for name, x in (("dense1", [1, 2, 3]), ("dense2", [-1, 0.1, 1]),
                        ("interface", [0, 0, 1])):
            probe = np.array(x)
            z = (b @ probe) / np.diag(a)
            for tag, result in (("x", probe), ("z", z), ("Sx", d @ probe - c @ z),
                                ("Px", preconditioner @ probe)):
                (directory / f"{name}-{tag}.petsc").write_bytes(encode_vec(result))
        x = direct + np.arange(size) * 1e-12
        (directory / "outer-x.petsc").write_bytes(encode_vec(x))
        (directory / "tree.txt").write_text("KSP Object: 2 MPI processes\n  type: fgmres\n")
        metrics = {"approx": arm, "ranks": 2, "iterations": 5, "reason": 2, "rtol": 1e-8,
                   "atol": 1e-50, "max_it": 200, "rhs_norm": np.linalg.norm(rhs),
                   "true_norm": np.linalg.norm(j @ x - rhs), "setup_seconds": 0,
                   "outer_seconds": 0.01, "outer_pc_apply_seconds": 0.005,
                   "outer_pc_apply_calls": 5, "velocity_handle_ids": [0, 1, 0],
                   "outer_velocity_calls": [5, 5, 0], "probe_velocity_calls": [0, 3, 0]}
        (directory / "metrics.json").write_text(json.dumps(metrics))


def attach_launch_evidence(base):
    """Build matching fixture receipts through independently written byte inventories."""
    executable = base / "eonsim"
    executable.write_bytes(b"capture test executable")
    replay = base / "pipe3d_frozen_schur"
    replay.write_bytes(b"replay test executable")
    case = base / "official_pipe3d_comparison.yaml"
    partition = base / "partition"
    (partition / "manifest.yaml").write_text("ranks: 32\n")
    partition_hashes = {path.name: digest(path) for path in partition.iterdir()}
    start = base / "capture-start.json"
    mpi = ["mpirun", "-n", "32", "--map-by", "core", "--bind-to", "core", "--report-bindings"]
    start.write_text(json.dumps({
        "schema": 2, "run": str(base), "mpi": mpi,
        "exe": str(executable), "case": str(case), "partition": str(partition),
        "ranks": 32, "job_id": "901",
        "inputs": {"exe_sha256": digest(executable), "case_sha256": digest(case),
                   "partition_sha256": partition_hashes},
    }))
    hash_start = digest(start)
    tag = f"protocol_hash={hash_start} step=1 attempt=1 identity_mode=capture"
    log = base / "solver.stdout"
    old_lines = log.read_text().splitlines()
    accepted = old_lines[3] + " snes_iterations=2"
    solver = old_lines[2].replace("ranks=2", "ranks=32") + (
        f" {tag} ksp=preonly pc=lu linear_started=2 linear_completed=2 "
        "snes_reason=2 ksp_reason=4 pc_rebuild_retries=0"
    )
    linear = [line + f" {tag} newton={i} pc_attempt=1 ksp_reason=4"
              for i, line in enumerate(old_lines[:2], start=1)]
    log.write_text("\n".join([*linear, solver, accepted]) + "\n")
    (base / "solver.stderr").write_text("")
    streams = ("operators.petsc", "rhs-stream.petsc", "direct-stream.petsc")
    outputs = {name: digest(base / name) for name in (*streams, "solver.stdout", "solver.stderr", "run.exit")}
    finish = base / "capture-finish.json"
    finish.write_text(json.dumps({
        "schema": 2, "start_sha256": hash_start, "sha256": outputs,
        "argv": [*mpi, str(executable), "-case", str(case), "-partition", str(partition), "-stop_after", "1",
                 "-linear_protocol_hash", hash_start, "-linear_capture_only", "true",
                 "-ksp_type", "preonly", "-pc_type", "lu", "-pc_factor_mat_solver_type", "superlu_dist",
                 "-ksp_view_mat", f"binary:{streams[0]}::append",
                 "-ksp_view_rhs", f"binary:{streams[1]}::append",
                 "-ksp_view_solution", f"binary:{streams[2]}::append"],
    }))
    capture_path = base / "capture.json"
    capture = json.loads(capture_path.read_text())
    capture["sha256"].update(outputs)
    capture.update(schema=2, attempt=1, rows=15, total_corrections=2,
                   accepted_line=accepted, solver_line=solver, linear_line=linear[1],
                   partition_sha256=partition_hashes,
                   start_sha256=hash_start, finish_sha256=digest(finish),
                   run=str(base), case=str(case), partition=str(partition), job_id="901")
    capture["objects"] = {
        name: {"stream": stream, "offset": (base / stream).stat().st_size - (base / name).stat().st_size,
               "bytes": (base / name).stat().st_size}
        for name, stream in zip(("operator.petsc", "rhs.petsc", "direct.petsc"), streams)
    }
    capture_path.write_text(json.dumps(capture))
    for index, arm in enumerate(("diagonal", "nodal")):
        directory = base / arm
        for prefix in ("rows", "slots"):
            header = (directory / f"{prefix}-0.csv").read_text().splitlines()[0]
            for rank in range(2, 32):
                (directory / f"{prefix}-{rank}.csv").write_text(header + "\n")
        for filename in ("solver.stdout", "solver.stderr", "petsc-profile.txt"):
            (directory / filename).write_text("fixture\n")
        (directory / "run.exit").write_text("0\n")
        metrics_file = directory / "metrics.json"
        metrics = json.loads(metrics_file.read_text())
        metrics["ranks"] = 32
        metrics_file.write_text(json.dumps(metrics))
        receipt = {
            "schema": 2, "approx": arm, "job_id": str(902 + index),
            "argv": [*mpi, str(replay), str(base), str(case), str(partition),
                     str(base / f"{arm}.partial" / "arm"), "-pc_plan_schur_approx", arm],
            "capture_sha256": digest(capture_path), "step": 1, "attempt": 1, "ordinal": 2,
            "correction": 2, "partition_sha256": partition_hashes, "exe_sha256": digest(replay),
            "input_sha256": {key: digest(base / key)
                             for key in ("operator.petsc", "rhs.petsc", "direct.petsc")}
                            | {"case.yaml": digest(case)},
            "output_sha256": {path.name: digest(path) for path in directory.iterdir()},
        }
        (directory / "arm-receipt.json").write_text(json.dumps(receipt))


class AuditTests(unittest.TestCase):
    def setUp(self):
        self.directory = tempfile.TemporaryDirectory(dir=HERE)
        self.addCleanup(self.directory.cleanup)
        self.base = Path(self.directory.name)
        fixture(self.base)

    def run_audit(self, expected, *, diagnostic=True):
        result = self.base / "audit.json"
        run = subprocess.run([sys.executable, "-B", str(HERE / "verify_frozen_schur.py"),
                              "--frozen", str(self.base), "--raw", str(self.base),
                              "--partition", str(self.base / "partition"),
                              "--diagonal", str(self.base / "diagonal"),
                              "--nodal", str(self.base / "nodal"), "--output", str(result),
                              *(["--diagnostic"] if diagnostic else [])],
                             capture_output=True, text=True)
        report = json.loads(result.read_text()) if result.is_file() else None
        self.assertEqual(run.returncode, expected, (run.stdout, run.stderr, report))
        return report

    def test_complete_capture(self):
        report = self.run_audit(0)
        self.assertEqual(report["status"], "diagnostic")
        self.assertEqual(report["provenance"]["records"]["operator.petsc"]["ordinal"], 2)
        nodal = report["arms"]["nodal"]
        self.assertEqual(nodal["constraints"]["free_interface_alias_slots"], 4)
        self.assertEqual(nodal["constraints"]["essential_interface_alias_slots"], 2)
        pressure = nodal["pressure"]
        self.assertEqual(pressure["inverse"]["node_groups_by_size"], {"1": 1, "3": 1})
        self.assertGreater(pressure["probes"]["interface"]["observed_px_vs_direct_reference"]
                           ["relative_l2"], 0)
        self.assertTrue(nodal["outer"]["passes_reported_outer_target"])

    def test_bad_pressure_matmult(self):
        (self.base / "nodal" / "interface-Px.petsc").write_bytes(encode_vec(np.zeros(3)))
        report = self.run_audit(1)
        self.assertIn("nodal/interface: observed_px_vs_approx_formula", report["failed"])

    def test_wrong_ordinal(self):
        capture_path = self.base / "capture.json"
        capture = json.loads(capture_path.read_text())
        capture.update(ordinal=1, correction=1, linear_line="linear_residual solve=1 norm=0")
        capture_path.write_text(json.dumps(capture))
        report = self.run_audit(1)
        self.assertTrue(any("byte-identical" in failure for failure in report["failed"]))

    def test_preserve_missing_probe(self):
        (self.base / "nodal" / "interface-z.petsc").unlink()
        report = self.run_audit(2)
        self.assertIn("pressure", report["arms"]["diagonal"])
        self.assertTrue(any("interface-z.petsc" in item for item in report["incomplete"]))

    def test_legacy_capture_refused_for_acceptance(self):
        report = self.run_audit(1, diagnostic=False)
        self.assertTrue(any("capture schema 2" in item for item in report["failed"]))

    def test_bound_capture_and_both_arms(self):
        attach_launch_evidence(self.base)
        report = self.run_audit(0, diagnostic=False)
        self.assertEqual(report["status"], "passed")
        self.assertEqual(report["arms"]["nodal"]["receipt"]["job"], "903")

    def test_mixed_arm_files_rejected_before_probes(self):
        attach_launch_evidence(self.base)
        path = self.base / "nodal" / "outer-x.petsc"
        path.write_bytes(path.read_bytes() + b"corruption")
        report = self.run_audit(1, diagnostic=False)
        self.assertTrue(any("SHA-256 mismatch" in item and "outer-x.petsc" in item
                            for item in report["failed"]))

    def test_arm_with_different_ordinal_rejected(self):
        attach_launch_evidence(self.base)
        path = self.base / "nodal" / "arm-receipt.json"
        receipt = json.loads(path.read_text())
        receipt["ordinal"] = 1
        path.write_text(json.dumps(receipt))
        report = self.run_audit(1, diagnostic=False)
        self.assertTrue(any("same frozen correction" in item for item in report["failed"]))

    def test_retry_before_first_ksp_rejected_even_with_matching_hashes(self):
        attach_launch_evidence(self.base)
        log = self.base / "solver.stdout"
        log.write_text("step_retry=1 time=0 next_dt=5e-5\n" + log.read_text())
        finish_path = self.base / "capture-finish.json"
        finish = json.loads(finish_path.read_text())
        finish["sha256"]["solver.stdout"] = digest(log)
        finish_path.write_text(json.dumps(finish))
        capture_path = self.base / "capture.json"
        capture = json.loads(capture_path.read_text())
        capture["sha256"]["solver.stdout"] = digest(log)
        capture["finish_sha256"] = digest(finish_path)
        capture_path.write_text(json.dumps(capture))
        report = self.run_audit(1, diagnostic=False)
        self.assertTrue(any("unexpected rejected attempt" in item for item in report["failed"]))


if __name__ == "__main__":
    unittest.main()
