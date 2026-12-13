"""Synthetic continuous timing contract. No solver or physical qualification."""

from argparse import Namespace
from copy import deepcopy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.workflow.common import input_digest, sha256
from scripts.workflow.examples.fsi_auto import generate, DECK, solver_options
from scripts.workflow.fsi_evidence import gate, Rejected
from scripts.workflow.fsi_timing import check_output, preflight, registered_specs
from scripts.workflow.planner import plan
from scripts.workflow.verify import verify, validate


def output(last):
    for step in range(1, last + 1):
        yield "linear_residual solve=1 norm=1e-13 rhs_norm=1e-6"
        yield ("solver_report ranks=32 dofs=288326 ksp=fgmres snes_reason=2 ksp_reason=3 "
               "linear_started=1 linear_completed=1 true_residual_checks=1")
        for rank in range(32):
            yield f"solver_rank_report rank={rank} owned={9010 + (rank < 6)} host=mock"
        yield (f"fsi_step={step} time={step*1e-4} accepted_dt=0.0001 snes_iterations=1 "
               "endpoint_min_fluid_j=1 endpoint_min_solid_j=1 residual=1e-13")
        yield (f"fsi_step_timing step={step} elapsed={step} step_seconds=1 before_attempt_seconds=0 "
               "prepare_seconds=0 nonlinear_seconds=1 observe_commit_seconds=0 checkpoint_seconds=0 "
               "output_report_seconds=0")


class Timing(unittest.TestCase):
    def fixture(self, steps, pairs):
        inputs = Path(self.enterContext(TemporaryDirectory())).resolve()
        (inputs / "part32").mkdir()
        for name in (DECK, "lumen.msh", "wall.msh", "part32/manifest.yaml"):
            (inputs / name).write_text(name)
        args = Namespace(experiment="prediction", steps=steps, pairs=pairs, directory=inputs,
                         binary="/mock/eonsim", partition="debug", minutes=60, disk_mb=10, mem_mb=8192,
                         max_parallel=1, decision=[("A", "RUN"), ("B", "RUN")], verifier_input=[],
                         verifier=dict(kind="external", command=[
                             "{python}", "{root}/scripts/workflow/fsi_external.py", "{work}", "{verdict}",
                             "--repo", "{root}", "--spec", "{inputs}/@run@.json"]))
        cases = plan(generate(args), dict(partition="debug", nodes=1, cpus_per_node=64, mem_mb=65536,
                                         free_disk_mb=4096, max_minutes=120), [])["cases"]
        requests = {}
        for case in cases:
            arm = case["pair"]["arm"]
            lock = dict(case_id="official-pipe3d-A", source_sha="a"*40, relevant_source="b"*40,
                        binary_sha256="c"*64, yaml_sha256=sha256(inputs / DECK),
                        mesh_sha256={n: sha256(inputs / n) for n in ("lumen.msh", "wall.msh")},
                        partition_sha256=sha256(inputs / "part32/manifest.yaml"),
                        dependencies=dict(petsc="3.23.7", mpi="mock", configuration_sha256="d"*64,
                                          partition_tree=input_digest(inputs / "part32")),
                        ranks=32, threads=1, binding="core", initial_state="official cold start",
                        first_step=1, last_step=steps, dt=1e-4, protocol="FSI-QUAL-01", output_protocol="mock",
                        solver_options=solver_options("A", capture=False, leg=arm))
            requests[arm] = dict(identity=lock)
            path = inputs / (case["id"] + ".json")
            path.write_text(json.dumps(dict(schema=1, profile="pipe_timing", async_case_id=case["id"],
                                            identity=lock, config={})))
            args.verifier_input.append(str(path))
        registered_specs(cases, args.verifier_input, requests)
        digests = {p.name: input_digest(p) for p in inputs.iterdir()}
        for case in cases:
            case.update(input_sha256=digests, binary_sha256="c"*64)
        return inputs, cases

    def test_twenty_mock_arms_through_external_receipts(self):
        count = 0
        for steps, pairs in ((4, 1), (20, 1), (80, 3), (80, 5)):
            inputs, cases = self.fixture(steps, pairs)
            self.assertEqual("".join(c["pair"]["arm"] for c in cases), "ABBAABBAAB"[:2*pairs])
            for case in cases:
                with self.subTest(pairs=pairs, case=case["id"]):
                    preflight(case, inputs, "a"*40)
                    raw = Path(self.enterContext(TemporaryDirectory())).resolve() / "raw"
                    raw.mkdir()
                    tokens = dict(inputs=str(inputs), work=str(raw), ranks="32", binary=case["binary"],
                                  python=sys.executable, root=str(ROOT))
                    launch = dict(case=case, source_sha="a"*40, argv=[v.format_map(tokens) for v in case["command"]],
                                  env=dict(OMP_NUM_THREADS="1", MKL_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1"))
                    (raw / "launch.json").write_text(json.dumps(launch))
                    (raw / "solver.stdout").write_text("\n".join(output(steps)))
                    (raw / "run.exit").write_text("0")
                    (raw / "petsc-events.txt").write_text("Event Stage 0\nKSPSolve")
                    manifest = dict(schema=1, files={p.name: dict(sha256=sha256(p)) for p in raw.iterdir()})
                    (raw.parent / "manifest.json").write_text(json.dumps(manifest))
                    receipt = verify(case["verify"], raw, tokens)
                    self.assertEqual(receipt["status"], "PASS", receipt)
                    self.assertEqual(receipt["audit"]["scope"]["profile"], "pipe_timing")
                    self.assertEqual(receipt["metrics"]["steps_checked"], steps)
                    (raw / "run.exit").write_text("1")
                    self.assertEqual(verify(case["verify"], raw, tokens)["status"], "BLOCKED")
                    count += 1
        self.assertEqual(count, 20)

    def test_preflight_rejects_mixed_identity_paths_and_options(self):
        inputs, cases = self.fixture(4, 1)
        for extra in (["-restart", "bad"], ["-ksp_rtol", "1"], ["-linear_evidence_prefix", "x"]):
            case = deepcopy(cases[0])
            case["command"].extend(extra)
            with self.assertRaises(ValueError):
                preflight(case, inputs, "a"*40)
        with self.assertRaises(ValueError):
            preflight(cases[0], inputs, "f"*40)
        for path in ("{inputs}/../bad", "{inputs}//bad", "{inputs}/{work}"):
            audit = deepcopy(cases[0]["verify"])
            audit["command"][-1] = path
            with self.assertRaises(ValueError):
                validate(audit)
        cases[0]["verify"]["command"] = cases[1]["verify"]["command"]
        with self.assertRaises(ValueError):
            preflight(cases[0], inputs, "a"*40)

    def test_bad_reports(self):
        lines = list(output(4))
        for bad in (lines[1:], lines[:-1], lines[:1]+lines[2:], lines[:2]+lines[3:], lines+lines,
                    lines[:-1]+[lines[-1].replace("elapsed=4", "elapsed=nan")]):
            with self.assertRaises(ValueError):
                check_output(bad, 4, {}, gate)
        with self.assertRaises(Rejected):
            check_output([lines[1].replace("ksp_reason=3", "ksp_reason=-3")], 4, {}, gate)
        with self.assertRaises(Rejected):
            check_output([lines[0].replace("1e-13", "1.01e-12")], 4, {}, gate)


if __name__ == "__main__":
    unittest.main()

