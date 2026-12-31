"""Deterministic negative cases, independent of CPU performance."""
from pathlib import Path
import tempfile
import unittest
from run import history, compare_history, resolve, select, validate, verify_linear, inactive


class Profiles(unittest.TestCase):
    def test_thresholds_do_not_leak(self):
        for bad in ({"-ksp_rtol": 1}, {"threads": {"icc": 0}},
                    {"features": {"depth": 7}}, {"features": {"feedback_rank": 1}},
                    {"features": {"ritz": "false"}}):
            with self.assertRaises(ValueError):
                resolve("fluid", {}, bad)

    def test_no_coupling_on_independent_equations(self):
        for model in ("fluid", "solid"):
            opts, fallback = resolve(model, {}, {"features": {"feedback_rank": 4, "condense": True},
                                                "threads": {"write": 2}})
            self.assertFalse(opts)
            self.assertEqual(len(fallback), 3)

    def test_mixed_compatibility(self):
        flags = {"-ksp_type": "fgmres", "-nonlinear_true_residual": True}
        cfg = {"features": {"history": True, "depth": 4, "outer": True, "packed": True},
               "threads": {"assembly": 2, "halo": 2}}
        opts, fallback = resolve("fluid", flags, cfg)
        self.assertFalse(fallback)
        self.assertEqual(opts["-nonlinear_krylov_history"], 4)
        flags["-snes_mf"] = True
        opts, fallback = resolve("fluid", flags, cfg)
        self.assertEqual(opts, {"-eon_threads_assembly": 2})
        self.assertTrue(fallback)

    def test_require_real_reuse(self):
        opts = {"-nonlinear_krylov_predict": True, "-eon_p0_ritz": True}
        log = "linear_residual step=1 nonzero_guess=0\nstrict_ritz rank=2 accepted=0\n"
        self.assertEqual(len(inactive(log, opts)), 2)
        self.assertFalse(inactive(log.replace("=0", "=1"), opts))

    def test_same_repeat_decision(self):
        times = {"base": [46.702, 46.717, 46.472], "vec": [46.487, 47.819, 46.548],
                 "fallback": [20., 21., 22.]}
        self.assertEqual(select(times, "base", 0., {"fallback"})[0], "base")
        times["gain"] = [40., 41., 40.]
        self.assertEqual(select(times, "base", .03, {"fallback"})[0], "gain")
        times["gain"][0] = float("nan")
        with self.assertRaises(ValueError):
            select(times, "base", .03, set())

    def test_terminal_tolerance_comes_from_case(self):
        flags = {"-nonlinear_true_residual": True, "-ksp_rtol": 1.e-11, "-ksp_atol": 1.e-14,
                 "-nonlinear_inexact_newton": True}
        gate = ("linear_residual step=1 ksp_reason=2 ksp_iterations=4 norm=1e-13 "
                "rhs_norm=1 requested_atol=1e-14 requested_rtol=")
        with self.assertRaises(ValueError):
            verify_linear(gate + "1e-9", flags)
        self.assertEqual(verify_linear(gate + "1e-9\n" + gate + "1e-11", flags), 8)
        with self.assertRaises(ValueError):
            verify_linear(gate.replace("norm=1e-13", "norm=nan") + "1e-11", flags)

    def test_bad_or_missing_history(self):
        gates = {"relative_l2": 1.e-7, "absolute_l2": 1.e-10}
        ref = history("fsi_step=1 time=0.1 body_balance=0")
        for log in ("", "fsi_step=1 time=0.1 body_balance=nan", "fsi_step=1 time=0.1 body_balance=0.01"):
            with self.assertRaises(ValueError):
                compare_history(ref, history(log), gates)

    def test_reject_invalid_fields(self):
        gates = {"relative_l2": 1.e-7, "absolute_l2": 1.e-10}
        template = ('<VTKFile><UnstructuredGrid><Piece><PointData>'
                    '<DataArray type="Float64" format="ascii">{}</DataArray>'
                    '</PointData></Piece></UnstructuredGrid></VTKFile>')
        with tempfile.TemporaryDirectory() as tmp:
            a, b = Path(tmp)/"a", Path(tmp)/"b"
            a.mkdir()
            b.mkdir()
            (a/"x.vtu").write_text(template.format("0 1"))
            for value in ("0 2", "nan 1", "1"):
                (b/"x.vtu").write_text(template.format(value))
                with self.assertRaises(ValueError):
                    validate(a, b, gates)
            (b/"x.vtu").write_text(template.format("0 1"))
            self.assertEqual(validate(a, b, gates), 0)
            (b/"extra.vtu").write_text(template.format("0 1"))
            with self.assertRaises(ValueError):
                validate(a, b, gates)


if __name__ == "__main__":
    unittest.main()
