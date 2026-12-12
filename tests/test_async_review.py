"""Exercise small local receipts without launching any solver, scheduler or model."""

import sys
import tempfile
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts.workflow import archive, notify, performance, report, resume
from scripts.workflow.common import read, sha256, write


def experiment(pairs):
    plan = dict(source_sha="a" * 40, cases=[], partition="debug")
    results = {}
    for i in range(1, pairs + 1):
        for arm in ("AB" if i % 2 else "BA"):
            name = f"{arm}{i}"
            plan["cases"].append(dict(
                id=name, binary_sha256="e" * 64, needs=[], input_sha256={},
                resources=dict(exclusive=True, ranks=4, threads=3, nodes=2,
                               minutes=10, mem_mb=128),
                pair=dict(group="schur", signature="fixed", index=i, arm=arm)))
            results[name] = dict(id=name, status="PASS", nodelist="n01",
                                 job_id=str(len(results) + 30), attempt=1,
                                 sequence=len(results), ranks=4, nodes=2, threads=3,
                                 source_sha=plan["source_sha"],
                                 elapsed_s=i if arm == "A" else 1,
                                 max_rss_mb=64, reason="converged", metrics={})
    return plan, results


class PairedRuns(unittest.TestCase):
    def test_screen_and_median(self):
        for count in (1, 3, 5):
            item = performance.compare(*experiment(count))["schur"]
            self.assertEqual(item["status"], "SCREEN" if count == 1 else "PAIRED")
            self.assertEqual(item["median_A_over_B"], (count + 1) / 2)
            self.assertEqual(item["max_A_over_B"], count)

    def test_invalid_whole_group(self):
        for changed in ({"nodelist": "n02"}, {"attempt": 2}, {"elapsed_s": 0},
                        {"status": "FAIL"}, {"ranks": 8}, {"sequence": 8}):
            plan, results = experiment(3)
            results["B2"].update(changed)
            self.assertEqual(performance.compare(plan, results)["schur"]["pairs"], [])
        for key, value in (("binary_sha256", "f" * 64), ("resources", dict(exclusive=False)),
                           ("input_sha256", {"case.yaml": "a" * 64}), ("restart_from", "other")):
            plan, results = experiment(1)
            plan["cases"][1][key] = value
            self.assertEqual(performance.compare(plan, results)["schur"]["status"], "EXCLUDED")


class Handoff(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.batch = Path(tmp.name)
        self.plan, self.results = experiment(1)
        write(self.batch / "plan.yaml", self.plan)
        self.plan["spec_sha256"] = sha256(self.batch / "plan.yaml")
        self.input = self.batch / "inputs" / "A1" / "config.yaml"
        self.input.parent.mkdir(parents=True)
        self.input.write_text("steps: 1")
        for case in self.plan["cases"]:
            case["input_set"] = "A1"
            case["input_sha256"]["config.yaml"] = sha256(self.input)
        write(self.batch / "resource_plan.json", self.plan)
        write(self.batch / "source.json", {"source_sha": self.plan["source_sha"],
            "plan_sha256": sha256(self.batch / "resource_plan.json")})
        for name, result in self.results.items():
            raw = self.batch / "cases" / name / "1" / "raw"
            raw.mkdir(parents=True)
            (raw / "data.txt").write_text("original")
            result["manifest_sha256"] = archive.seal(raw)
            receipt = raw.parent / "result.json"
            write(receipt, result)
            result["result_sha256"] = sha256(receipt)
        self.raw = raw

    def publish(self):
        write(self.batch / "jobs.json", {"results": self.results})
        report.finalize(self.batch, self.plan, self.results)

    def test_nonterminal_cannot_publish(self):
        self.results["A1"]["status"] = "RUNNING"
        with self.assertRaises(ValueError):
            self.publish()
        self.assertFalse((self.batch / report.READY).exists())

    def test_mixed_outcomes_can_only_revise(self):
        self.results["A1"].update(status="FAIL", reason="diverged")
        self.publish()
        self.assertIn("FAIL", resume.resume(self.batch))
        self.assertEqual(len(read(self.batch / "summary.json")["history"]), 1)
        resume.decide(self.batch, "REVIEWING", "initial")
        with self.assertRaises(ValueError):
            resume.decide(self.batch, "ACCEPTED", "ignore failure")
        resume.decide(self.batch, "REVISE", "fix instability")
        self.assertIn("REVISE", resume.resume(self.batch))

    def test_accept_once_after_review(self):
        self.publish()
        with self.assertRaises(ValueError):
            resume.decide(self.batch, "ACCEPTED", "premature")
        resume.decide(self.batch, "REVIEWING", "checking")
        resume.decide(self.batch, "ACCEPTED", "matched")
        self.assertIn("at_utc", read(self.batch / "decision.json"))
        with self.assertRaises(ValueError):
            resume.decide(self.batch, "REVISE", "replacement")
        self.assertIn("ACCEPTED", resume.resume(self.batch))

    def test_mutated_raw_prevents_acceptance(self):
        self.publish()
        resume.decide(self.batch, "REVIEWING", "checking")
        (self.raw / "data.txt").write_text("changed")
        with self.assertRaises(ValueError):
            resume.decide(self.batch, "ACCEPTED", "invalid")

    def test_mutated_input_prevents_acceptance(self):
        self.publish()
        resume.decide(self.batch, "REVIEWING", "checking")
        self.input.write_text("steps: 2")
        with self.assertRaisesRegex(ValueError, "archived input"):
            resume.decide(self.batch, "ACCEPTED", "invalid")

    def test_bound_receipts(self):
        self.publish()
        for path in [self.batch / name for name in (*report.FILES, report.READY, "event.json")] + [
                self.raw.parent / "manifest.json", self.raw.parent / "result.json"]:
            original = path.read_bytes()
            path.write_bytes(original + b"x")
            with self.assertRaises(ValueError):
                resume.resume(self.batch)
            path.write_bytes(original)

    def test_lost_result_while_queued_still_hands_off(self):
        (self.raw.parent / "result.json").unlink()
        self.publish()
        summary = read(self.batch / "summary.json")
        self.assertEqual(summary["results"]["B1"]["status"], "BLOCKED")
        self.assertEqual(summary["performance"]["schur"]["status"], "EXCLUDED")
        self.assertEqual([item["id"] for item in summary["history"]], ["A1"])
        self.assertIn("BLOCKED", resume.resume(self.batch))

    def test_history_preserves_allocation_cost_but_not_solver_metrics(self):
        self.results["A1"].update(allocation_s=37)
        self.publish()
        history = read(self.batch / "summary.json")["history"][0]
        self.assertEqual((history["nodes"], history["threads"], history["allocation_s"]),
                         (2, 3, 37))
        self.assertNotIn("metrics", history)

    def test_local_opt_in_delivery(self):
        hook = self.batch / "consumer file"
        hook.write_text('#!/bin/sh\necho "$1" >> "$1.log"\n')
        hook.chmod(0o700)
        with self.assertRaises(ValueError):
            notify.dispatch(self.batch, hook)
        self.publish()
        with self.assertRaises(ValueError):
            notify.dispatch(self.batch, Path("untrusted"))
        self.assertTrue(notify.dispatch(self.batch, hook))
        self.assertFalse(notify.dispatch(self.batch, hook))
        self.assertEqual((self.batch / "event.json.log").read_text().splitlines(),
                         [str(self.batch.resolve() / "event.json")])

    def test_nonzero_delivery_not_automatically_retried(self):
        self.publish()
        hook = self.batch / "broken"
        hook.write_text("#!/bin/sh\nexit 18\n")
        hook.chmod(0o700)
        with self.assertRaises(RuntimeError):
            notify.dispatch(self.batch, hook)
        self.assertFalse(notify.dispatch(self.batch, hook))
        self.assertEqual(read(self.batch / "notification.json")["exit_code"], 18)


if __name__ == "__main__":
    unittest.main()
