"""Targeted ASYNC handshake, raw-evidence failures and reuse policy."""

import copy
import hashlib
import json
from pathlib import Path
import runpy
import struct
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch


OVERLAY = Path(__file__).resolve().parents[1]
SCRIPT = OVERLAY / "scripts/workflow/fsi_external.py"
sys.path.insert(0, str(SCRIPT.parent))
from fsi_evidence import Rejected, Unavailable, classify, sha256
from fsi_external import Artifacts, native_svfsi, power


class ExternalTests(unittest.TestCase):
    def setUp(self):
        trial = self.enterContext(tempfile.TemporaryDirectory(dir=Path(__file__).parent))
        self.base = Path(trial)
        self.raw = self.base / "raw"
        self.raw.mkdir()
        self.seal = self.base / "audit.json"
        self.verdict = self.base / "verdict.json"

    def invoke(self, data=None, commit_bytes=None, profile="four_vec", diagnostic=True):
        name = "capture.petsc"
        if data is not None:
            (self.raw / name).write_bytes(data)
        # These plausible-looking scalars and solver exit values never qualify a raw gate.
        (self.raw / "run.exit").write_text("0\n")
        (self.raw / "history.csv").write_text("step,residual\n1,0\n")
        hashes = {name: hashlib.sha256(commit_bytes or data or b"missing").hexdigest()}
        config = {"captures": [name], "rows": 2}
        self.seal.write_text(json.dumps(dict(schema=1, profile=profile, raw_sha256=hashes, config=config)))
        command = [sys.executable, "-B", str(SCRIPT), str(self.raw), str(self.verdict),
                   "--spec", str(self.seal), "--repo", str(OVERLAY)]
        if diagnostic:
            command += ["--profile", profile]
        result = subprocess.run(command, text=True, capture_output=True)
        self.assertTrue(self.verdict.is_file(), result.stderr)
        receipt = json.loads(self.verdict.read_text(encoding="utf-8"))
        self.assertEqual(result.returncode, {"PASS": 0, "FAIL": 1, "BLOCKED": 2}[receipt["status"]])
        return receipt

    @staticmethod
    def vectors(action=(4.0, 3.0)):
        return b"".join(struct.pack(">2i2d", 1211214, 2, *vec) for vec in
                        ((2.0, 1.0), (4.0, 3.0), (0.2, 0.3), action))

    def test_original_rhs_and_operator_action(self):
        ok = self.invoke(self.vectors())
        self.assertEqual(ok["status"], "PASS")
        self.assertEqual(ok["metrics"]["frozen_returns"], 1)

    def test_real_violation_overrides_exit_and_csv(self):
        bad = self.invoke(self.vectors((4.1, 3.0)))
        self.assertEqual(bad["status"], "FAIL")
        self.assertGreater(bad["metrics"]["max_dut_action_gate_ratio"], 1)

    def test_missing_capture_rejects_all_scalar_evidence(self):
        self.assertEqual(self.invoke()["status"], "BLOCKED")

    def test_hash_mismatch(self):
        self.assertEqual(self.invoke(self.vectors((5.0, 3.0)), self.vectors())["status"], "BLOCKED")

    def test_invalid_binary(self):
        self.assertEqual(self.invoke(self.vectors()[:-1])["status"], "BLOCKED")

    def test_nonfinite_state_cannot_pass_a_finite_action_check(self):
        data = self.vectors()
        data = data[:8] + struct.pack(">d", float("nan")) + data[16:]
        self.assertEqual(self.invoke(data)["status"], "BLOCKED")

    def test_default_release_invocation_rejects_diagnostic_spec(self):
        result = self.invoke(self.vectors(), diagnostic=False)
        self.assertEqual((result["status"], result["profile"]), ("BLOCKED", "pipe"))
        self.assertIn("differs", result["reason"])

    def test_full_pipe_requires_sealed_sources(self):
        self.assertEqual(self.invoke(self.vectors(), profile="pipe")["status"], "BLOCKED")

    def test_unknown_native_status_cannot_pass(self):
        tool = SimpleNamespace(replay=lambda *_: {"status": "CONVERGED_WITHOUT_CHECKS",
                                                   "explicit_gate": {"residual": 0.5, "limit": 1}})
        with patch("fsi_external.module", return_value=tool):
            with self.assertRaisesRegex(Unavailable, "unknown svFSI"):
                native_svfsi(OVERLAY, Artifacts(self.raw, {}), {"capture_dir": ".", "calls": [["FS", 1]]}, {})

    def test_power_rejects_stale_nonzero_rank_before_replay(self):
        paths = {}
        for side in ("candidate", "reference"):
            for rank in (0, 1):
                sums = f"{side}_rank{rank}_sums.csv"
                terms = f"{side}_rank{rank}_terms.csv"
                step = 2 if (side, rank) == ("reference", 1) else 1
                paths[sums] = "ranks,rank,step,time,accepted_dt,evaluation_time\n" + (
                    f"2,{rank},{step},0.0001,0.0001,0.00006666666666666667\n")
                paths[terms] = "operand\n1\n"
        for name, contents in paths.items():
            (self.raw / name).write_text(contents, encoding="utf-8")
        artifacts = Artifacts(self.raw, {name: sha256(self.raw / name) for name in paths})
        tool = SimpleNamespace(replay=lambda *_: ({"solid": {"count": 1}, "fluid": {"count": 1}},
                                                   {"fluid": 1., "solid": 1.}))
        with patch("fsi_external.module", return_value=tool):
            with self.assertRaisesRegex(Unavailable, "rank 1"):
                power(OVERLAY, artifacts, artifacts, {"candidate": "candidate", "reference": "reference"},
                      2, 1, 1e-4, 1e-4, {})

    def test_partition_rejects_hdf5_external_storage(self):
        import h5py
        from fsi_pipe_audit import self_contained_datasets

        with h5py.File(self.raw / "rank.h5", "w") as shard:
            shard.create_dataset("local", data=[1])
            shard.create_dataset("external", shape=(1,), dtype="i", external=[("unsealed.bin", 0, 4)])
            self_contained_datasets(shard, ["local"])
            with self.assertRaisesRegex(Unavailable, "sealed shard"):
                self_contained_datasets(shard, ["external"])

    def test_replay_writes_fresh_scoped_receipt_and_preserves_it(self):
        functions = runpy.run_path(str(OVERLAY / "docs/research/data/fsi-auto-01-12/replay_qual_originals.py"))
        replay = functions["replay_receipt"]
        data = self.raw / "capture.petsc"
        data.write_bytes(self.vectors())
        args = SimpleNamespace(output=self.base, overlay=OVERLAY, repo=OVERLAY)
        hashes = {data.name: sha256(data)}
        config = {"captures": [data.name], "rows": 2}
        with patch("builtins.print"):
            replay(args, "fresh", self.raw, "four_vec", hashes, config)
        path = self.base / "fresh.json"
        saved = path.read_bytes()
        self.assertEqual(json.loads(saved)["status"], "PASS")
        data.write_bytes(self.vectors((5.0, 3.0)))
        with self.assertRaises(FileExistsError):
            replay(args, "fresh", self.raw, "four_vec", hashes, config)
        self.assertEqual(path.read_bytes(), saved)


class RegistryTests(unittest.TestCase):
    def setUp(self):
        checksum = "e" * 64
        self.value = dict(case_id="official-pipe3d-A", source_sha="a" * 40, relevant_source="c" * 40,
                          binary_sha256=checksum, yaml_sha256=checksum, mesh_sha256={"fluid": checksum},
                          partition_sha256=checksum, dependencies=dict(petsc="3.23.7", mpi="Open MPI 4.1.8", partition_tree=checksum,
                                                                        configuration_sha256=checksum),
                          ranks=32, threads=1, binding="core", solver_options=["-ksp_type", "fgmres"],
                          initial_state="cold", first_step=1, last_step=80, dt=0.0001,
                          output_protocol="all endpoints", protocol="FSI-QUAL-01")
        self.history = dict(runs=[dict(identity=copy.deepcopy(self.value), archive_id="qual/862", run_id="862",
                                      manifest_sha256=checksum, historical_independent_receipt_sha256=checksum,
                                      qualification={"native": "PASS", "mass": "FAIL"},
                                      reverify=["raw_frozen"], raw_available=True)])

    def decision(self, name, ready=False):
        return classify(self.history, dict(identity=self.value, scopes=[name],
                                          fresh_inputs_ready=ready))["decision"]

    def test_registry_identity_conflicts(self):
        record = self.history["runs"][0]
        record["terminal"] = ["862", "case", "COMPLETED", "0:0"]
        self.assertEqual(self.decision("native"), "REUSE")
        for index, bad in [(0, "863"), (2, "FAILED"), (3, "1:0")]:
            altered = record["terminal"].copy()
            altered[index] = bad
            with patch.dict(record, terminal=altered):
                self.assertEqual(self.decision("native", True), "BLOCKED")
        with patch.dict(self.history, runs=[record, copy.deepcopy(record)]):
            self.assertEqual(self.decision("native", True), "BLOCKED")
        with patch.dict(self.history, schema=2):
            self.assertEqual(self.decision("native", True), "BLOCKED")

    def test_git_sha_alone_does_not_require_run(self):
        self.value["source_sha"] = "b" * 40
        self.assertEqual(self.decision("native"), "REUSE")

    def test_changed_binary_and_known_runnable_inputs(self):
        self.value["binary_sha256"] = "f" * 64
        self.assertEqual(self.decision("native", True), "RUN")
        self.assertEqual(self.decision("native"), "BLOCKED")

    def test_unbound_partition_cannot_authorize_reuse_or_duplicate(self):
        self.history["runs"][0]["identity"]["dependencies"]["partition_tree"] = None
        self.assertEqual(self.decision("native", True), "BLOCKED")
        del self.value["dependencies"]["partition_tree"]
        self.assertEqual(self.decision("native", True), "BLOCKED")

    def test_uncovered_scopes(self):
        self.assertEqual(self.decision("raw_frozen"), "REVERIFY")
        self.assertEqual(self.decision("mass", True), "BLOCKED")
        self.assertEqual(self.decision("unavailable", True), "BLOCKED")

    def test_archive_without_independent_receipt_cannot_be_reused(self):
        del self.history["runs"][0]["historical_independent_receipt_sha256"]
        self.assertEqual(self.decision("native"), "BLOCKED")

    def test_matching_failure_blocks_reuse_even_if_pass_appears_first(self):
        other = copy.deepcopy(self.history["runs"][0])
        other["run_id"] = "different-attempt"
        other["qualification"]["native"] = "FAIL"
        self.history["runs"].append(other)
        self.assertEqual(self.decision("native", True), "BLOCKED")


class PipeEndpointTests(unittest.TestCase):
    def test_restart_uses_accepted_attempt_not_staged_reference(self):
        from fsi_external import predecessor
        with tempfile.TemporaryDirectory() as temp:
            cases = Path(temp).resolve() / "cases"
            parent = cases / "pipe-a-01/2"
            root = cases / "pipe-a-04/1/raw"
            root.mkdir(parents=True)
            (parent / "raw/checkpoint").mkdir(parents=True)
            files = {"checkpoint/current": "EONSim_checkpoint_v3 generation_42",
                     "audit-index.json": json.dumps({"1": {"checkpoint": "checkpoint/generation_42"}})}
            for key, text in files.items():
                (parent / "raw" / key).write_text(text)
            manifest = parent / "manifest.json"
            manifest.write_text(json.dumps({"files": {k: {"sha256": sha256(parent / "raw" / k)} for k in files}}))
            prior = dict(id="pipe-a-01", attempt=2, manifest_sha256=sha256(manifest), status="PASS")
            verdict = parent / "verdict.json"
            verdict.write_text("signed fixture")
            audit = dict(scope=dict(case="pipe-a-01", first=1, last=1, profile="pipe"),
                         manifest_sha256=sha256(manifest), verdict=verdict.name, verdict_sha256=sha256(verdict))
            result = parent / "result.json"
            result.write_text(json.dumps(dict(**prior, source_sha="a"*40, audit=audit)))
            prior["result_sha256"] = sha256(result)
            launch = root / "launch.json"
            launch.write_text(json.dumps(dict(previous=prior, case=dict(restart_from="pipe-a-01", needs=["pipe-a-01"]))))
            raw = Artifacts(root, {"launch.json": sha256(launch)})
            lock = dict(source_sha="a"*40, case_id="official-pipe3d-A", first_step=2)
            previous, entry = predecessor(raw, lock)
            self.assertEqual(previous.root, parent / "raw")
            self.assertEqual(entry["checkpoint"], "checkpoint/generation_42")
            verdict.write_text("tampered")
            with self.assertRaisesRegex(Unavailable, "verdict changed"):
                predecessor(raw, lock)

    def test_original_field_rms_limit_applies_to_captured_final_vector(self):
        import numpy as np
        from fsi_pipe_audit import check_snes_rms

        initial = np.array([1.0, 2.0])
        final = np.array([1e-12 + 1e-8, 1e-12 + 2e-8])
        slots = np.array([0, 3])
        with patch("fsi_pipe_audit.BLOCKS", (("velocity", 0, 3, 1), ("pressure", 3, 4, 1))):
            metrics = {}
            check_snes_rms(initial, final, slots, 1, metrics)
            self.assertEqual(metrics["max_field_rms_ratio"], 1)
            final[1] = np.nextafter(final[1], np.inf)
            with self.assertRaisesRegex(Rejected, "pressure raw SNES RMS"):
                check_snes_rms(initial, final, slots, 1, {})

    def test_terminal_residual_accumulates_signed_terms(self):
        import numpy as np
        from fsi_pipe_audit import endpoint_residual

        table = np.array([[[0, 1], [1, 0]]])
        term = np.array([[[3., 2.], [1., -1.]]])
        batch = SimpleNamespace(test=table, local=None, apply=lambda *a, **k: [(None, slice(None), term)])
        weak = SimpleNamespace(scatter=lambda v, i, t: np.add.at(v, i, t))
        protocol = SimpleNamespace(rhs_sign=-1, residual_atol=2e-12, residual_rtol=2048*np.finfo(float).eps)
        self.assertEqual(endpoint_residual(weak, [batch], np.array([-2., -3.]), protocol), 0.)
        with self.assertRaisesRegex(Rejected, "independent weak form"):
            endpoint_residual(weak, [batch], np.array([-2., -3.1]), protocol)

    def test_reduced_endpoint_uses_master_and_sorted_ghosts(self):
        import numpy as np
        from fsi_pipe_audit import check_reduced

        partition = [(np.array([0, 1]), np.array([0, 1])), (np.array([1, 0]), np.array([1, 0]))]
        free = np.full((2, 10), -1)
        free[0, [0, 4, 7]] = 0
        free[1, :2] = [1, 2]
        physical = np.zeros((2, 10))
        physical[0, [0, 4, 7]] = [3., .01, 3.]
        physical[1, :2] = [5., 6.]
        values = [np.array([3., 5., 6.]), np.array([5., 6., 3.])]
        check_reduced(partition, free, physical, values, 3)
        values[0][1:] = [6., 5.]
        with self.assertRaisesRegex(Rejected, "ghost differs"):
            check_reduced(partition, free, physical, values, 3)

    def test_physical_checkpoint_binds_accepted_snes_state(self):
        import numpy as np
        from fsi_pipe_audit import check_endpoint_state

        old = np.array([[5., 1.], [2., 4.]])
        new = np.array([[5., 4.], [8., 4.]])
        representatives = np.array([[0, 1], [1, 0]])
        check_endpoint_state(old, new, representatives, np.array([3., 6.]), 1)
        with self.assertRaisesRegex(AssertionError, "SNES stage does not match"):
            check_endpoint_state(old, new, representatives, np.array([6., 3.]), 1)

        previous = np.array([[1.]])
        stage = np.array([1e-5])
        checkpoint = previous + (stage - previous)/(2/3)
        inverse = previous + (2/3) * (checkpoint - previous)
        self.assertGreater(abs(inverse.item() - stage.item()), 1e-18 + 2e-15*abs(stage.item()))
        check_endpoint_state(previous, checkpoint, np.array([[0, 0]]), stage, 80)
        with self.assertRaisesRegex(AssertionError, "SNES stage does not match"):
            check_endpoint_state(previous, checkpoint + 1e-10, np.array([[0, 0]]), stage, 80)


if __name__ == "__main__":
    unittest.main()
