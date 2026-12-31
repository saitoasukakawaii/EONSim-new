"""Verify the archived feedback variants without meshes or solver runs."""
import hashlib
import importlib
import json
from pathlib import Path
import subprocess
import sys
import unittest


ARCHIVE = Path(__file__).resolve().parents[1] / "research/experiments/cmame_feedback"
PATCHES = {
    "00-matnest.patch": "1eb5a96b071910f935c2b40a0eefbfe8a1591f1cde0fa692ca6263f0b1b3263b",
    "01-joint.patch": "bf5d33e33c6b584e264d9b8f3314756b53c7250c1f7474edf1745f06621f0ebe",
    "02-woodbury.patch": "38d3663120bbd33130a71efdb18678cad566b491acf1c43259f729cd5de5ada9",
    "03-pressure.patch": "6f5a538fc8aeafc863053432f6c1b901fd61cd8bc3228f753fec47d3a1e63638",
}
PROFILES = {
    "joint": (5, "edcfb292a31de01abdc26a61fa2c931e42b3692fe7a13b8e73d0b0ea69d1f062"),
    "woodbury": (10, "24faceeef8ccd7c82b758ee129eb0dbb32c69ee4d42757c32285cbc7999bb1f2"),
    "pressure": (16, "d4ee36eb419e1ea34c925e1ede37d78f68cd3199393e73c080623ff8e67451d6"),
}


class FeedbackArchive(unittest.TestCase):
    def test_source_only(self):
        self.assertEqual({p.name for p in ARCHIVE.glob("*.patch")}, set(PATCHES))
        for name, expected in PATCHES.items():
            patch = (ARCHIVE / name).read_bytes().replace(b"\r\n", b"\n")
            self.assertEqual(hashlib.sha256(patch).hexdigest(), expected, name)
            stat = subprocess.check_output(["git", "apply", "--numstat", "-"],
                                           input=patch, cwd=ARCHIVE.parents[2])
            self.assertTrue(stat)
            for line in stat.decode().splitlines():
                added, removed, path = line.split("\t")
                self.assertTrue(added.isdigit() and removed.isdigit())
                self.assertRegex(path, r"^(src|include)/[a-z0-9_/]+\.(cpp|hpp)$")

    def test_original_options(self):
        sys.path.insert(0, str(ARCHIVE))
        self.addCleanup(sys.path.remove, str(ARCHIVE))
        for name, (count, expected) in PROFILES.items():
            study = importlib.import_module(name)
            self.assertEqual(len(set(study.ARMS)), count)
            configs = [study.profile(grid, arm, steps, stage)
                       for arm in study.ARMS for grid in ("34", "257")
                       for steps, stage in ((5, "smoke"), (20, "diagnostic"), (200, "formal"))]
            payload = json.dumps(configs, sort_keys=True).encode()
            self.assertEqual(hashlib.sha256(payload).hexdigest(), expected, name)


if __name__ == "__main__":
    unittest.main()
