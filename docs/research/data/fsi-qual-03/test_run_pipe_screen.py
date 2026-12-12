"""Exercise the option identity and runtime checks for paired experiments."""

from contextlib import redirect_stderr
import hashlib
from io import StringIO
import json
from pathlib import Path
import shlex
import sys
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from run_pipe_screen import (ARMS, COARSE, CONTROL_VALUES, argv, effective_error, leg_options, main,
                             outer_ksp_error, parse_options, probe_output_error, run, verify_probe)


KSP_VIEW = """KSP Object: 32 MPI processes
  type: fgmres
    restart=30, using Classical Gram-Schmidt
  maximum iterations=100, initial guess is zero
  tolerances: relative=1e-08, absolute=1e-12, divergence=10000.
  right preconditioning
  using UNPRECONDITIONED norm type for convergence test
PC Object: 32 MPI processes
"""
REPORT = "solver_report ranks=32 matrix_free=0 ksp=fgmres pc=fieldsplit true_residual_checks=3"


class PairOptions(unittest.TestCase):
    def test_bare_switch_does_not_remove_the_following_tolerance(self):
        options = parse_options(["-ksp_gmres_preallocate", "-ksp_rtol", "1e-8"])
        result = argv(["mpiexec", "-n", "32", "eonsim"], {**options, "-ksp_gmres_preallocate": "true"})
        self.assertEqual(result[-4:], ["-ksp_gmres_preallocate", "true", "-ksp_rtol", "1e-8"])

    def test_repeated_option_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            parse_options(["-ksp_rtol", "1e-8", "-KSP_RTOL", "1e-2"])

    def test_explicit_options_sources_and_prefixes_are_rejected(self):
        for name in ("-options_file", "-options_file_yaml", "-options_string_yaml", "-prefix_push", "-prefix_pop"):
            with self.subTest(name=name), self.assertRaisesRegex(ValueError, "flat solver option table"):
                parse_options([name, "external-settings"])

    def test_runtime_view_detects_changed_tolerance(self):
        control = {"-ksp_type": "fgmres"}
        self.assertIsNone(outer_ksp_error(KSP_VIEW, control))
        self.assertIn("fixed protocol", outer_ksp_error(KSP_VIEW.replace("1e-08", "1e-02"), control))

    def test_single_rank_runtime_view_has_a_singular_heading(self):
        view = KSP_VIEW.replace("32 MPI processes", "1 MPI process")
        control = {"-ksp_type": "fgmres"}
        self.assertIsNone(outer_ksp_error(view, control))
        self.assertIn("fixed protocol", outer_ksp_error(view.replace("restart=30", "restart=60"), control))

    def test_runtime_view_detects_trivial_restart_pair(self):
        control = {"-ksp_type": "fgmres"}
        candidate = {**control, "-ksp_gmres_restart": "60"}
        probe = KSP_VIEW.replace("restart=30", "restart=60")
        self.assertIsNone(outer_ksp_error(probe, candidate))
        self.assertIn("fixed protocol", outer_ksp_error(probe, control))

    def test_negative_numeric_argument_is_preserved(self):
        self.assertEqual(parse_options(["-fsi_power_audit_step", "-1"]), {"-fsi_power_audit_step": "-1"})

    def test_unused_predictor_option_rejects_trial(self):
        selected = {"-nonlinear_step_predict_newton": "1"}
        result = effective_error("solver_report ksp=fgmres", "Option left: name:-nonlinear_step_predict_newton value: 1",
                                 selected, "step_prediction", True)
        self.assertIn("unused", result)

    def test_enabled_but_declined_projection_is_a_real_trial(self):
        control = "solver_report ksp=fgmres recycle_projections=0"
        candidate = control + " predict_newton=1 predict_candidate_norm=-1"
        self.assertIsNone(effective_error(control, "", {}, "step_prediction", False))
        self.assertIsNone(effective_error(candidate, "", {}, "step_prediction", True))
        self.assertIsNotNone(effective_error(control, "", {}, "step_prediction", True))
        self.assertIsNotNone(effective_error(candidate, "", {}, "step_prediction", False))


class ProbeEvidence(unittest.TestCase):
    def check(self, arm, output, leg="B", stderr="", **extra):
        options = leg_options({"-ksp_type": "fgmres"}, arm, leg, True)
        return probe_output_error(output, stderr, {**options, **extra}, arm=arm, ranks=32)

    def test_infers_trial_and_rejects_contaminated_controls(self):
        base = KSP_VIEW + REPORT
        trial = base + " predict_newton=1 predict_candidate_norm=-1"
        self.assertIsNone(self.check("step_prediction", trial))
        self.assertIsNone(self.check("step_prediction", base, "A"))
        self.assertIsNotNone(self.check("step_prediction", trial, "A"))
        self.assertIsNotNone(self.check("step_prediction", trial + " predict_newton=1"))
        self.assertIsNotNone(self.check("step_prediction", trial, **ARMS["restart60"]))
        self.assertIsNotNone(self.check("step_prediction", trial + "\n  nodal_local_velocity"))
        err = "[0] Option left: name: -nonlinear_step_predict_newton value: 0"
        self.assertIn("unused", self.check("step_prediction", base, "A", err))

    def test_all_views_and_report_must_match(self):
        view = KSP_VIEW.replace("restart=30", "restart=90")
        self.assertIsNone(self.check("restart90", view + REPORT))
        for wrong in (KSP_VIEW + view, view + "KSP Object: 32 MPI processes\n",
                      view.replace("32 MPI processes", "1 MPI process"), view.replace("1e-08", "garbage")):
            self.assertIsNotNone(self.check("restart90", wrong + REPORT))
        for wrong in ("", REPORT.replace("ranks=32", "ranks=8"), REPORT.replace("matrix_free=0", "matrix_free=1"),
                      REPORT.replace("checks=3", "checks=0"), REPORT + "\n" + REPORT):
            self.assertIsNotNone(self.check("restart90", view + wrong))

    def test_velocity_coarse_tolerance_only_on_the_correct_32_children(self):
        def tree(prefix, tol, count=32):
            return KSP_VIEW + REPORT + "".join(
                f"\nsolver_node rank={i} prefix={prefix} ksp=gmres rtol={tol}" for i in range(count))
        arm = "velocity_coarse_tolerance"
        self.assertIsNone(self.check(arm, tree(COARSE, "1e-10"), "A"))
        self.assertIsNone(self.check(arm, tree(COARSE, "0.0000001")))
        for bad in (tree("pressure_", "1e-7"), tree(COARSE, "1e-7", 31), tree(COARSE, "1e-10"),
                    tree(COARSE, "1e-7").replace("rank=31", "rank=0")):
            self.assertIsNotNone(self.check(arm, bad))

    def test_runtime_counters_schur_names_and_policy_are_required(self):
        base = KSP_VIEW + REPORT
        for arm, marker in (
            ("adaptive_pc", " pc_matrix_probes=3 pc_reuses=0"),
            ("recycle", " recycle_vectors=3 recycle_projections=0"),
            ("newton_forcing", " inexact_linear_solves=3"),
            ("nodal_local_velocity", "\n  nodal_local_velocity"),
            ("measured_coarse", "\nphysics_coarse prefix=velocity policy=measured_single_owner decision=retain"),
            ("preallocate", "\n-ksp_gmres_preallocate true"),
            *((kind, f"\npressure_schur kind={kind} numerical_updates=1") for kind in ("lsc", "bfbt", "pcd")),
        ):
            with self.subTest(arm=arm):
                self.assertIsNotNone(self.check(arm, base))
                self.assertIsNone(self.check(arm, base + marker))
                self.assertIsNotNone(self.check(arm, base + marker, "A"))
        shell = base.replace("pc=fieldsplit", "pc=shell") + "\ndeflated_fgmres_stats rank=0 capacity=4"
        self.assertIsNone(self.check("deflation", shell))
        self.assertIsNotNone(self.check("deflation", shell.replace("capacity=4", "capacity=1")))
        self.assertIsNotNone(self.check("measured_coarse", base + "\nphysics_coarse decision=retain reason=explicit_coarse_options"))

    def test_method_and_outer_algorithm_are_observed(self):
        base = KSP_VIEW + REPORT
        self.assertIsNone(self.check("modified_gram_schmidt", base.replace("Classical", "Modified")))
        self.assertIsNotNone(self.check("modified_gram_schmidt", base + "\n  using Modified Gram-Schmidt"))
        self.assertIsNone(self.check("pipefgmres", base.replace("fgmres", "pipefgmres")))
        self.assertIsNotNone(self.check("pipefgmres", base.replace("fgmres", "pipefgmres", 1)))


class AsyncLeg(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name).resolve()
        self.receipt = self.root / "receipt"
        self.receipt.mkdir()
        self.exe = self.root / "solver file"
        self.exe.write_bytes(b"fixture")
        sha = hashlib.sha256(self.exe.read_bytes()).hexdigest()
        (self.receipt / "eonsim.sha256").write_text(f"{sha}  {self.exe}\n", encoding="utf-8")
        (self.receipt / "case.yaml").write_text("mesh: lumen.msh\n")
        (self.receipt / "source.commit").write_text("fixture")
        self.part = self.root / "part32"
        self.part.mkdir()
        (self.part / "partition").write_bytes(b"fixture")
        for mesh in ("lumen.msh", "wall.msh"):
            (self.root / mesh).write_bytes(mesh.encode())
        self.original = ["mpirun", "-n", "32", "--map-by", "core", "--bind-to", "core", str(self.exe),
                         "-case", "case.yaml", "-partition", str(self.part), "-stop_after", "80",
                         "-checkpoint", "checkpoint", "-log_view", ":petsc-profile.txt",
                         "-pc_recipe", "physics", "-pc_plan_schur_approx", "nodal", "-ksp_type", "fgmres",
                         "-ksp_pc_side", "right", "-nonlinear_true_residual", "true",
                         "-ksp_rtol", "1e-8", "-ksp_atol", "1e-12", "-ksp_max_it", "100"]

    def emit(self, dest, leg, *extra, arm="step_prediction"):
        (self.receipt / "launch-command.txt").write_text(shlex.join(self.original), encoding="utf-8")
        out = self.root / dest
        args = ["driver", str(self.receipt), str(out), arm, "--steps", "80",
                "--emit-async-leg", leg, *extra]
        with patch.object(sys, "argv", args), patch("run_pipe_screen.subprocess.run") as launch, redirect_stderr(StringIO()):
            self.assertEqual(main(), 0)
            launch.assert_not_called()
        return json.loads(out.read_text())

    def test_each_timed_leg_is_one_cold_solver_with_staged_inputs(self):
        a, b = self.emit("a.json", "A"), self.emit("b.json", "B")
        self.assertEqual([Path(p).name for p in a["inputs"]], ["case.yaml","lumen.msh","wall.msh","part32"])
        self.assertEqual(a["inputs"], b["inputs"])
        self.assertEqual(a["binary"], str(self.exe))
        opts = []
        for fragment in (a,b):
            self.assertEqual(fragment["resources"], dict(nodes=1, ranks=32, threads=1))
            self.assertEqual(fragment["checkpoint"], "checkpoint")
            self.assertNotIn("verify", fragment)
            cmd = fragment["command"]
            self.assertEqual(cmd.count("{binary}"), 1)
            opt = parse_options(cmd[cmd.index("{binary}")+1:])
            self.assertEqual(opt["-partition"], "{inputs}/part32")
            self.assertEqual(opt["-case"], "{inputs}/case.yaml")
            self.assertEqual(opt["-output"], "{work}/eonsim_pipe3d.vtu")
            self.assertEqual(opt["-checkpoint"], "{work}/checkpoint")
            self.assertEqual(opt["-stop_after"], "80")
            self.assertTrue({"-ksp_view", "-options_view", "-pc_plan_report", "-restart"}.isdisjoint(opt))
            self.assertEqual(opt["-ksp_gmres_restart"], "30")
            opts.append(opt)
        self.assertEqual([o.pop("-nonlinear_step_predict_newton") for o in opts], ["0","1"])
        self.assertEqual(*opts)

    def test_probe_is_separate_and_requires_effective_settings(self):
        fragment = self.emit("probe.json", "B", "--probe-only")
        cmd = fragment["command"]
        self.assertNotIn("/usr/bin/time", cmd)
        self.assertIn("{verdict}", fragment["verify"]["command"])
        opt = parse_options(cmd[cmd.index("{binary}")+1:])
        self.assertEqual(opt["-stop_after"], "1")
        self.assertIn("-ksp_view", opt)
        err = probe_output_error(KSP_VIEW, "", opt, arm="step_prediction",
                                 changes={"-nonlinear_step_predict_newton":"1"})
        self.assertIn("prediction setting", err)

    def test_rejects_duplicate_scheduling_and_heavy_capture(self):
        with self.assertRaises(SystemExit):
            self.emit("pair.json", "A", "--pairs", "1")
        self.original += ["-linear_evidence_prefix","capture"]
        with self.assertRaisesRegex(ValueError, "unsupported timing"):
            self.emit("heavy.json", "B")

    def test_single_factor_on_every_leg(self):
        for arm, changes in ARMS.items():
            with self.subTest(arm=arm):
                commands = [self.emit(arm + leg, leg, "--probe-only", arm=arm)["command"] for leg in "AB"]
                a, b = [parse_options(cmd[cmd.index("{binary}") + 1:]) for cmd in commands]
                self.assertEqual(a.keys(), b.keys())
                self.assertEqual({k: v for k, v in b.items() if a[k] != v}, changes)
                self.assertEqual({k: a[k] for k in changes}, {k: CONTROL_VALUES[k] for k in changes})
                self.assertEqual(sum(i != j for i, j in zip(*commands)), 1)

    def test_inexact_newton_excluded_from_fixed_gate_timings(self):
        with self.assertRaises(SystemExit):
            self.emit("forcing.json", "B", arm="newton_forcing")

    def test_rejects_unsafe_or_inconsistent_receipts(self):
        for flag, value in (("-output", "../out.vtu"), ("-solver_report", "false"),
                            ("-ksp_norm_type", "none"), ("-ksp_gmres_restart", "60"),
                            ("-nonlinear_step_predict_newton", "1"), ("-restart", "old"),
                            ("-ksp_view", "stdout"), ("-options_left", "--unknown")):
            with self.subTest(flag=flag), self.assertRaises(ValueError):
                self.original += [flag, value]
                try:
                    self.emit("bad.json", "A")
                finally:
                    del self.original[-2:]
        self.assertFalse((self.root / "bad.json").exists())
        self.exe.write_bytes(b"changed")
        with self.assertRaisesRegex(ValueError, "hash differs"):
            self.emit("changed.json", "B")

    def test_empty_partition_and_overwriting_fragment_rejected(self):
        self.emit("once.json", "A")
        with self.assertRaises(FileExistsError):
            self.emit("once.json", "B")
        (self.part / "partition").unlink()
        with self.assertRaisesRegex(ValueError, "empty part32"):
            self.emit("empty.json", "B")

    def test_standalone_rejects_bad_control_before_candidate_or_timing(self):
        self.emit("setup.json", "A")
        work = self.root / "screen"
        args = ["driver", str(self.receipt), str(work), "step_prediction", "--steps", "4"]
        with patch.object(sys, "argv", args), patch("run_pipe_screen.run", return_value=0) as launch, \
                patch("run_pipe_screen.read_output", return_value=(KSP_VIEW + REPORT + " predict_newton=1", "")):
            self.assertEqual(main(), 1)
            self.assertEqual(launch.call_count, 1)
        rows = json.loads((work / "run-order.json").read_text())
        self.assertTrue(all(row["process_returncode"] is None and row["qualification_error"] for row in rows))

    def test_standalone_probes_once_then_alternates(self):
        self.emit("setup.json", "A")
        args = ["driver", str(self.receipt), str(self.root / "screen"), "step_prediction",
                "--steps", "80", "--pairs", "3"]
        outputs = [(KSP_VIEW + REPORT + (" predict_newton=1" if leg == "B" else ""), "") for leg in "ABABBAAB"]
        with patch.object(sys, "argv", args), patch("run_pipe_screen.run", return_value=0) as launch, \
                patch("run_pipe_screen.read_output", side_effect=outputs):
            self.assertEqual(main(), 0)
        calls = [c.args[0] for c in launch.call_args_list]
        self.assertEqual(["-ksp_view" in c for c in calls], [True]*2 + [False]*6)
        self.assertEqual([c[c.index("-nonlinear_step_predict_newton")+1] for c in calls], list("01011001"))

    def test_external_probe_reads_sealed_work_and_writes_separate_verdict(self):
        fragment = self.emit("probe.json", "B", "--probe-only")
        work = self.root / "raw"
        work.mkdir()
        sha, command_hash = fragment["verify"]["command"][-2:]
        inputs = Path(__file__).resolve().parent
        command = [arg.format(work=work, inputs=inputs, binary=self.exe) for arg in fragment["command"]]
        launch = dict(argv=command, env={"OMP_NUM_THREADS": "1"}, case=dict(**fragment, binary_sha256=sha))
        (work / "launch.json").write_text(json.dumps(launch), encoding="utf-8")
        (work / "solver.stdout").write_text(KSP_VIEW + REPORT + " predict_newton=1")
        (work / "solver.stderr").write_text("")
        (work / "run.exit").write_text("0\n")
        for i, (leg, digest, expected) in enumerate((("B", sha, "PASS"), ("A", sha, "FAIL"), ("B", "0", "BLOCKED"))):
            before = {p: p.read_bytes() for p in work.iterdir()}
            verdict = self.root / f"{i}.json"
            self.assertEqual(verify_probe(work, verdict, "step_prediction", leg, digest, command_hash), i)
            self.assertEqual(json.loads(verdict.read_text())["status"], expected)
            self.assertEqual(before, {p: p.read_bytes() for p in work.iterdir()})
        command[command.index("--bind-to") + 1] = "none"
        (work / "launch.json").write_text(json.dumps(launch), encoding="utf-8")
        self.assertEqual(verify_probe(work, self.root / "bad-bind.json", "step_prediction",
                                     "B", sha, command_hash), 2)

    def test_standalone_inputs_remain_independent_regular_files(self):
        work = self.root / "leg"
        with patch("run_pipe_screen.subprocess.run") as launch:
            launch.return_value.returncode = 0
            self.assertEqual(run(self.original, self.receipt, work, {}), 0)
        for mesh in ("lumen.msh","wall.msh"):
            original = self.root / mesh
            self.assertFalse((work/mesh).is_symlink())
            self.assertFalse((work/mesh).samefile(original))
            original.write_bytes(b"changed")
            self.assertEqual((work/mesh).read_bytes(), mesh.encode())


if __name__ == "__main__":
    unittest.main()
