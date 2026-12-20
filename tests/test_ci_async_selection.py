"""Regression checks for Python-only workflow dependencies in incremental CI."""
import os
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts/cloud"))
import selection as ci

POLICY = ci.load_policy()
EXTERNAL = "tests/test_async_fsi_external.py"
BUNDLE = "tests/test_async_fsi_weak_bundle.py"
WEAK = "docs/research/data/fsi-qual-01/weak-form/"


class WorkflowSelection(unittest.TestCase):
    def selected(self, *paths):
        plan = ci.classify(paths, POLICY)
        self.assertEqual(plan["tests"], [])
        self.assertEqual(plan["ignored"], [])
        self.assertEqual(plan["python"], sorted(set(plan["python"])))
        return set(plan["python"])

    def test_each_async_test_selects_itself(self):
        for path in (ROOT / "tests").glob("test_async_*.py"):
            name = path.relative_to(ROOT).as_posix()
            with self.subTest(name=name):
                self.assertIn(name, self.selected(name))

    def test_sessions_and_persist(self):
        for module in ("session_event", "session_controller", "codex_session", "fsi_evidence"):
            self.assertTrue({"tests/test_async_session_controller.py", "tests/test_async_codex_session.py"}
                            <= self.selected(f"scripts/workflow/{module}.py"))
        for module in ("persist", "persist_snapshot", "persist_state", "persist_server"):
            checks = self.selected(f"scripts/workflow/{module}.py")
            self.assertIn("tests/test_async_persist.py", checks)
            self.assertNotIn(EXTERNAL, checks)

    def test_runtime_imports_override_documentation_ignore(self):
        for source in ("fsi-auto-01-12/replay_qual_originals.py", "fsi-auto-01-12/registry.json",
                       "fsi-qual-01/replay_power.py", "fsi-qual-02/frozen_reference.py",
                       "fsi-qual-03/run_pipe_screen.py", "fsi-validation-01/field-comparison/tools/native_reader.py",
                       "fsi-validation-01/field-comparison/tools/audit_native.py",
                       "fsi-validation-01/trajectory/tools/verify_direct_step.py"):
            with self.subTest(source=source):
                self.assertTrue({EXTERNAL, BUNDLE} <= self.selected("docs/research/data/" + source))
        for name in ("verify.py", "weak_form.py", "test_verify.py", "requirements.txt"):
            self.assertTrue({EXTERNAL, BUNDLE, WEAK + "test_verify.py"} <= self.selected(WEAK + name))
        self.assertEqual(ci.classify([WEAK + "README.md"], POLICY)["python"], [])

    def test_fsi_and_overlapping_paths(self):
        for module in ("fsi_pipe_audit", "fsi_external", "fsi_limits", "fsi_weak_bundle",
                       "fsi_capture_index", "fsi_power_capture", "examples/fsi_auto", "verify"):
            self.assertTrue({EXTERNAL, BUNDLE} <= self.selected(f"scripts/workflow/{module}.py"))
        self.selected(EXTERNAL, BUNDLE, WEAK + "verify.py")

    @patch.dict(os.environ, {"GITHUB_ACTIONS": "true", "GH_TOKEN": "fixture"}, clear=True)
    @patch.object(ci.subprocess, "run")
    def test_pipe3d_schur_checker_has_yaml_and_scientific_wheels(self, run):
        checker = "docs/research/data/fsi-benchmark-01/next-schur-validation/test_frozen_schur.py"
        ci.check_scripts([checker])
        install, test = run.call_args_list
        for name in ("numpy", "scipy", "PyYAML"):
            self.assertTrue(any(arg.startswith(name + "==") for arg in install.args[0]))
        self.assertNotIn("GH_TOKEN", test.kwargs["env"])

    @patch.dict(os.environ, {"GITHUB_ACTIONS": "true", "GH_TOKEN": "fixture"}, clear=True)
    @patch.object(ci.subprocess, "run")
    def test_wheels_installed_once_only_for_scientific_checks(self, run):
        ci.check_scripts(["tests/test_async_persist.py"])
        self.assertEqual(run.call_count, 1)
        run.reset_mock()
        ci.check_scripts([EXTERNAL, BUNDLE])
        self.assertEqual(run.call_count, 3)
        install, first, second = run.call_args_list
        self.assertIn("pip", install.args[0])
        self.assertEqual(first.kwargs["env"]["PYTHONPATH"], second.kwargs["env"]["PYTHONPATH"])
        for call in run.call_args_list:
            self.assertNotIn("GH_TOKEN", call.kwargs["env"])
            self.assertTrue(call.kwargs["check"])


if __name__ == "__main__":
    unittest.main()
