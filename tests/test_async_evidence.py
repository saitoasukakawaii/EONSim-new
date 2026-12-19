"""Offline checks for attempt sealing and independent workflow gates."""

import csv
import hashlib
import json
import os
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow import archive, verify


class Evidence(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.work = Path(tmp.name).resolve() / "raw"
        self.work.mkdir()
        self.path = self.work / "metrics.csv"
        self.path.write_text("residual\n1e-8\n")
        self.spec = dict(kind="csv", path=self.path.name, rows=1, max_abs={"residual": 1e-8})

    def result(self, **spec):
        return verify.verify(spec or self.spec, self.work,
                             {"work": str(self.work), "python": sys.executable})

    def test_seal(self):
        folder = self.work / "sub"
        folder.mkdir()
        (folder / "dump").write_bytes(b"p" * 1048580)
        receipt = archive.seal(self.work)
        manifest = self.work.parent / "manifest.json"
        self.assertEqual(receipt, hashlib.sha256(manifest.read_bytes()).hexdigest())
        self.assertEqual(json.loads(manifest.read_text())["files"]["sub/dump"]["bytes"], 1048580)
        archive.check(self.work, receipt)
        with self.assertRaises(FileExistsError):
            archive.seal(self.work)
        for change in ("extra", "changed", "removed", "manifest"):
            with self.subTest(change=change):
                if change == "extra":
                    (folder / "additional").touch()
                elif change == "changed":
                    self.path.write_text("residual\n9e-8\n")
                elif change == "removed":
                    self.path.unlink()
                else:
                    manifest.write_text("{}")
                with self.assertRaises(ValueError):
                    archive.check(self.work, receipt)
                (folder / "additional").unlink(missing_ok=True)
                self.path.write_text("residual\n1e-8\n")

    def test_unsafe_evidence_paths(self):
        candidate = self.work / "link"
        for target in (self.work.parent, self.path):
            candidate.symlink_to(target)
            with self.assertRaises(ValueError):
                archive.seal(self.work)
            candidate.unlink()
        os.mkfifo(candidate)
        with self.assertRaises(ValueError):
            archive.seal(self.work)
        candidate.unlink()
        self.path.unlink()
        with self.assertRaises(ValueError):
            archive.seal(self.work)

    def test_csv(self):
        outcome = self.result()
        self.assertEqual(outcome["status"], "PASS")
        self.assertEqual(outcome["metrics"]["max_abs.residual"], 1e-8)
        for content, status in [
                ("residual\n-1.01e-8\n", "FAIL"), ("residual\nnan\n", "FAIL"),
                ("residual\n", "BLOCKED"), ("x\n3\n", "BLOCKED"),
                ("residual,residual\n1,0\n", "BLOCKED"), ("residual\n0\n0\n", "BLOCKED")]:
            self.path.write_text(content)
            with self.subTest(content=content):
                self.assertEqual(self.result()["status"], status)

    def test_validation(self):
        for changes in [{"path": "../a"}, {"path": "/tmp/a"}, {"path": "C:/tmp/a"}, {"path": r"..\data"}, {"rows": 0},
                        {"rows": True}, {"max_abs": {}}, {"max_abs": {"x": float("inf")}},
                        {"kind": "unknown"}, {"extra": 1}]:
            with self.subTest(changes=changes), self.assertRaises(ValueError):
                verify.validate({**self.spec, **changes})
        with self.assertRaises(ValueError):
            verify.validate(dict(kind="external", command=["x"]))
        with self.assertRaises(ValueError):
            verify.validate(dict(kind="external", command=["x", "/old/raw", "{verdict}"]))
        with self.assertRaises(ValueError):
            verify.validate(dict(kind="external", command=["x", "{work.__class__}", "{verdict}"]))

    def test_stored_pipe_endpoint(self):
        # FSI-VAL-01 job 854 used the last ~1e-4 s of a fixed 0.008 s window.
        # EONSim records 9.9999999999992456e-05 s after end-time clipping.
        work = (Path(__file__).resolve().parents[1] / "docs/research/data/fsi-validation-01"
                / "trajectory/steps/step-080-job-854")
        spec = dict(kind="fsi", path="eonsim_pipe3d_restart79.csv", first_step=80,
                    last_step=80, start_time=0.0079, dt=0.0001, max_residual=1e-8, max_power=1e-7)
        outcome = verify.verify(spec, work, {})
        self.assertEqual(outcome["status"], "PASS", outcome)
        self.assertEqual(outcome["metrics"]["max_power"], 4.6566128730773926e-09)

    def test_fsi_restart(self):
        spec = dict(kind="fsi", path=self.path.name, first_step=3, last_step=4,
                    start_time=0.2, dt=0.1, max_residual=1e-8, max_power=0.01, max_mass=0.1)
        first = dict(step=3, time=0.3, accepted_dt=0.1, stage_min_fluid_j=1.0, stage_min_solid_j=1.0,
                     endpoint_min_fluid_j=0.9, endpoint_min_solid_j=0.8, residual=1e-9,
                     evaluation_body_power=4, evaluation_interface_power=4, evaluation_power_balance=0,
                     stage_inlet_flow=4, stage_outlet_flow=3, stage_wall_flux=1, stage_mass_residual=0)

        def run(**changes):
            with self.path.open("w", newline="") as stream:
                writer = csv.DictWriter(stream, fieldnames=first.keys())
                writer.writeheader()
                writer.writerow(first)
                writer.writerow({**first, "step": 4, "time": 0.4, **changes})
            return self.result(**spec)

        self.assertEqual(run()["status"], "PASS")
        for changes in [dict(step=3), dict(accepted_dt=0.2), dict(time=0.5), dict(residual=1),
                        dict(stage_min_solid_j=0), dict(evaluation_body_power=3),
                        dict(evaluation_body_power=3, evaluation_power_balance=-1),
                        dict(stage_mass_residual=1), dict(stage_wall_flux=0, stage_mass_residual=1)]:
            with self.subTest(changes=changes):
                self.assertEqual(run(**changes)["status"], "FAIL")

    def test_fresh_external_verdict(self):
        def run(body, code):
            script = self.work.parent / "checker.py"
            script.write_text("from pathlib import Path\nimport sys\n"
                              "assert (Path(sys.argv[1]) / 'metrics.csv').is_file()\n"
                              f"Path(sys.argv[2]).write_text({body!r})\nraise SystemExit({code})\n")
            return self.result(kind="external", command=["{python}", str(script), "{work}", "{verdict}"])

        self.assertEqual(run('{"status":"PASS"}', 0)["status"], "PASS")
        self.assertEqual(run('{"status":"FAIL"}', 1)["status"], "FAIL")
        for body, code in [('{"status":"PASS"}', 1), ('{"status":"FAIL","status":"PASS"}', 0),
                           ('{"status":"PASS","metrics":{"x":NaN}}', 0),
                           (r'{"status":"PASS","reason":"\ud800"}', 0), ("", 0)]:
            with self.subTest(body=body):
                self.assertEqual(run(body, code)["status"], "BLOCKED")

    def test_missing_or_linked_external_verdict(self):
        (self.work.parent / "verdict.json").write_text('{"status":"PASS"}')
        for body in ("pass", "Path(sys.argv[2]).symlink_to(Path(sys.argv[1]).parent/'verdict.json')"):
            script = self.work.parent / "checker.py"
            script.write_text("import sys\nfrom pathlib import Path\n" + body)
            result = self.result(kind="external", command=["{python}", str(script), "{work}", "{verdict}"])
            self.assertEqual(result["status"], "BLOCKED", result)


if __name__ == "__main__":
    unittest.main()
