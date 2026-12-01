"""Exercise the selector on unmodified job 707 receipts, with no MPI launch.

Run: python3 -B test_coupled_coarse_choice.py /path/to/completed/707
"""
import json
from pathlib import Path
import sys
import tempfile
import unittest

from coupled_coarse_choice import decide, parser


class ChoiceTests(unittest.TestCase):
    def choice(self, *options):
        args = parser().parse_args([str(self.archive), str(self.archive / "baseline/capture.json"),
            "--min-processes", "1", "--rss-cap-bytes", str(140 * 2**30), "--mumps-cap-mb", "1024",
            "--applications", "372", "--switch-margin", "0.01", *options])
        return decide(args)

    def test_actual_pilots(self):
        result = self.choice()
        self.assertEqual(result["runner_arm"], "one-mumps")
        self.assertEqual(len(result["candidates"]), 6)
        self.assertEqual(result["candidates"]["baseline"]["ranks"], 32)
        self.assertEqual(result["candidates"]["one-mumps"]["ranks"], 1)
        self.assertIn("cgs-refine-always", result["exclusions"])
        self.assertEqual(result, self.choice())

    def test_floor_memory_and_hysteresis(self):
        self.assertEqual(self.choice("--min-processes", "8")["runner_arm"], "rows256")
        self.assertEqual(self.choice("--mumps-cap-mb", "515")["runner_arm"], "rows1024")
        self.assertEqual(self.choice("--incumbent", "rows512", "--min-processes", "2")["runner_arm"], "rows512")
        self.assertIsNone(self.choice("--rss-cap-bytes", "1000")["runner_arm"])
        self.assertEqual(self.choice("--incumbent", "one-mumps", "--min-processes", "2")["runner_arm"], "baseline")

    def test_domain_and_caller_options(self):
        self.assertIsNone(self.choice("--applications", "373")["runner_arm"])
        self.assertIsNone(self.choice("--explicit-coarse")["runner_arm"])
        args = parser().parse_args([str(self.archive), str(self.archive / "rows128/capture.json"),
            "--min-processes", "2", "--rss-cap-bytes", str(140 * 2**30), "--applications", "372",
            "--switch-margin", "0.01"])
        self.assertIn("digest mismatch", decide(args)["reason"])

    def test_uniform_parent_votes(self):
        proposal = self.choice()["proposal_sha256"]
        votes = [dict(rank=i, proposal_sha256=proposal, approve=True) for i in range(64)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "votes.json"
            def voted(records, *options):
                path.write_text(json.dumps(records))
                return self.choice("--rank-votes", str(path), *options)
            self.assertEqual(voted(votes)["runner_arm"], "one-mumps")
            self.assertIsNone(voted(votes, "--min-processes", "4")["runner_arm"])
            self.assertIsNone(voted(votes[:-1])["runner_arm"])
            self.assertIsNone(voted(votes[:-1] + [votes[0]])["runner_arm"])
            votes[-1]["approve"] = False
            self.assertIn("parent 63 vetoed", voted(votes)["reason"])

    def test_missing_or_modified_evidence(self):
        original = self.archive
        with tempfile.TemporaryDirectory() as tmp:
            self.archive = Path(tmp)
            self.assertIsNone(self.choice()["runner_arm"])
            for name in ("allocation.txt", "provenance.json", "postflight.json", "ladder-summary.json"):
                (self.archive / name).symlink_to(original / name)
            for arm in ("baseline", "one-mumps", "rows1024"):
                folder = self.archive / arm
                folder.mkdir()
                (folder / "capture.json").symlink_to(original / arm / "capture.json")
                gate = folder / "frozen-gate.json"
                if arm == "one-mumps":
                    data = json.loads((original / arm / gate.name).read_text())
                    data["eligible"] = False
                    gate.write_text(json.dumps(data))
                else:
                    gate.symlink_to(original / arm / gate.name)
            decision = self.choice()
            self.assertEqual(decision["runner_arm"], "rows1024")
            self.assertIn("digest mismatch", decision["exclusions"]["one-mumps"])
            (self.archive / "baseline/frozen-gate.json").unlink()
            self.assertIsNone(self.choice()["runner_arm"])


if __name__ == "__main__":
    ChoiceTests.archive = Path(sys.argv.pop(1)).resolve()
    unittest.main()
