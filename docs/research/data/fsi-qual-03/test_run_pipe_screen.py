"""Exercise the option identity and runtime checks for paired experiments."""

import unittest

from run_pipe_screen import argv, effective_error, parse_options


class PairOptions(unittest.TestCase):
    def test_bare_switch_does_not_remove_the_following_tolerance(self):
        options = parse_options(["-ksp_gmres_preallocate", "-ksp_rtol", "1e-8"])
        result = argv(["mpiexec", "-n", "32", "eonsim"], {**options, "-ksp_gmres_preallocate": "true"})
        self.assertEqual(result[-4:], ["-ksp_gmres_preallocate", "true", "-ksp_rtol", "1e-8"])

    def test_repeated_option_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "repeated"):
            parse_options(["-ksp_rtol", "1e-8", "-ksp_rtol", "1e-5"])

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
