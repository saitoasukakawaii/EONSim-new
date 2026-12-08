"""Exercise the option identity and runtime checks for paired experiments."""

import unittest

from run_pipe_screen import argv, effective_error, outer_ksp_error, parse_options


KSP_VIEW = """KSP Object: 32 MPI processes
  type: fgmres
    restart=30, using Classical Gram-Schmidt
  maximum iterations=100, initial guess is zero
  tolerances: relative=1e-08, absolute=1e-12, divergence=10000.
  right preconditioning
  using UNPRECONDITIONED norm type for convergence test
PC Object: 32 MPI processes
"""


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


if __name__ == "__main__":
    unittest.main()
