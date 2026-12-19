"""Offline STABILIZE-03 regressions. No solver or production data required."""

from decimal import Decimal as D
from pathlib import Path
from fractions import Fraction as Q
import sys
from types import SimpleNamespace
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts/workflow"))
from closure_sections import be_port
from closure_history import acceleration_weights, variants
from closure_stokes import assemble as stokes_residual
from closure_intervals import closed_cover, flux
from closure_flux import face_flux, interval_defects
from fsi_evidence import Rejected, Unavailable
from fsi_external import weak_scalars
from fsi_pipe_audit import correction_factor, endpoint_residual
from fsi_wall_energy import wall_check, energy_force
from fsi_weak_row import element, replay, order_effects, relative_stage


class WeakReview(unittest.TestCase):
    def test_incremental_m94(self):
        from decimal import localcontext
        from fsi_weak_row import incremental_m94, cofactor, determinant
        for scale in (0., 1e-18, 1e-8, .1):
            g = scale*np.array([[1., 2., 0.], [0., -.5, .1], [.2, 0., .3]])
            with localcontext() as ctx:
                ctx.prec = 70
                f = [[D(int(i == j))+D.from_float(float(g[i, j])) for j in range(3)]
                     for i in range(3)]
                c = cofactor(f)
                jac = determinant(f, c)
                iso = D(4)*(-2*jac.ln()/3).exp()
                pressure = (D(20)*(jac-1)/3-iso*sum(x*x for row in f for x in row)/3)/jac
                ref = np.array([[float(iso*f[i][j]+pressure*c[i][j]) for j in range(3)]
                                for i in range(3)])
            np.testing.assert_allclose(incremental_m94(g, 10., .25), ref,
                                       atol=scale*1e-14, rtol=2e-14)
        for bad in (-np.eye(3), -2*np.eye(3), np.eye(2), np.full((3, 3), np.nan)):
            with self.assertRaises(Unavailable):
                incremental_m94(bad, 10., .25)
        with self.assertRaises(Unavailable):
            incremental_m94(np.eye(3), 10., .5)


    def test_cell_identity_and_independent_energy(self):
        from closure_actual import compare_cells
        ref = {i: (D(1), D(2)) for i in range(8)}
        terms = [dict(kind="solid_tets", node=38754, entity=i, term=k, value=float(j+1))
                 for i in ref for j, k in enumerate(("solid_inertia", "solid_m94"))]
        terms[0]["value"] = 1.125
        report = compare_cells(terms, ref, ref, [ref])
        self.assertEqual(D(report[0]["delta"]), D(".125"))
        for bad in (terms[:-1], terms+[terms[0]], [dict(terms[0], node=0)]+terms[1:]):
            with self.assertRaises((ValueError, Unavailable)):
                compare_cells(bad, ref, ref, [])
        with self.assertRaises((ValueError, Unavailable)):
            compare_cells(terms, ref, {**ref, 0: (D(1), D(3))}, [])


    def test_cancellation_and_both_monitor_conventions(self):
        x = np.array([1e20, 1., 0.])
        delta = np.array([10., 1., 0.])
        after = x - .25*delta
        for monitor in (delta, .25*delta):
            self.assertEqual(correction_factor(x, after, delta, monitor), .25)
        for monitor in (-delta, delta*.5, delta*[.25, .25, .5]+[0., 0., 1.]):
            with self.assertRaises(Rejected):
                correction_factor(x, after, delta, monitor)
        with self.assertRaises(Rejected):
            correction_factor(x, after+[0., 0., 1.], delta, delta)
        with self.assertRaises(Unavailable):
            correction_factor(x[:1], x[:1], delta[:1], delta[:1])

    def test_failed_endpoint_keeps_location(self):
        batch = SimpleNamespace(test=np.array([[[0, 1]]]), local=None,
                                apply=lambda *a, **k: [("term", slice(None), np.array([[[1., 2.]]]))])
        weak = SimpleNamespace(scatter=lambda v, i, t: np.add.at(v, i, t))
        protocol = SimpleNamespace(rhs_sign=-1, residual_atol=2e-12, residual_rtol=0.)
        metrics = {"weak_step": 80}
        with self.assertRaises(Rejected):
            endpoint_residual(weak, [batch], np.array([-1., -3.]), protocol, metrics, [(0, 0), (5, 8)])
        self.assertEqual((metrics["endpoint_row"], metrics["endpoint_node"], metrics["endpoint_slot"]),
                         (1, 5, 8))
        self.assertEqual(metrics["endpoint_signed_error"], -1.)

    def test_summary_excludes_per_cell_data(self):
        worst = dict(row=1, signed_error=3., limit=1., contributions=[
            dict(term="solid_m94", value=4., entity=17), dict(term="solid_inertia", value=-1.)])
        report = dict(residual=dict(worst=worst, max_row_ratio=3., first_failed=dict(row=0)),
                      independent_linear=dict(l2_true_residual=.1, limit=1.),
                      independent_csr=dict(l2_true_residual=.1, difference_from_direction_l2=.2),
                      dut_cross_check=dict(difference_l2=.3, limit=2.))
        metrics = {}
        weak_scalars(report, [(2, 3), (4, 8)], [0., 0.], SimpleNamespace(rhs_sign=1), metrics)
        self.assertEqual(metrics["weak_first_failed_row"], 0)
        self.assertEqual(metrics["weak_term_abs_sum"], 5.)
        self.assertEqual(metrics["weak_term_sum"], 3.)
        self.assertTrue(all(type(x) in (float, int) for x in metrics.values()))

    def test_stage_increment_survives_translation(self):
        base = (1e8, 0., 0., 0.)
        moved = (1e8, 0., 0., 1e-9)
        self.assertEqual(1e8+1e-9, 1e8)
        self.assertEqual(float(relative_stage(moved, base, 2., .75, .5)), 1e-9)
        self.assertEqual(relative_stage(base, base, 2., .75, .5), 0)

    def test_order_effects(self):
        values = order_effects("10", "7", "9", "4")
        self.assertEqual(values, dict(stage_first="-3", metric_after_stage="-3",
                                      metric_first="-1", stage_after_metric="-5",
                                      interaction="-2"))

    def test_rigid_rotation_and_translated_microstrain(self):
        x = [[D(int(i == j+1)) for j in range(3)] for i in range(4)]
        def stress(d):
            return element(x, d, [D(0)]*4, 1, 0, D(6), D(0), D(3))[1]
        rotation = [[-b-a, a-b, D(0)] for a, b, c in x]
        self.assertEqual(stress(rotation), 0)
        tiny = [[D("1e-12")*a, D(0), D(0)] for a, b, c in x]
        self.assertGreater(stress(tiny), 0)
        self.assertEqual(stress(tiny), stress([[v+D("1e8") for v in row] for row in tiny]))

    def test_affine_dilation_and_consistent_mass(self):
        # Positive unit tet, F=2I. P=K(J-1)F^-T=7I for K=2.
        x = [[D(int(i == j+1)) for j in range(3)] for i in range(4)]
        mass, stress = element(x, x, list(map(D, (0, 1, 2, 3))), 1, 0, D(6), D(0), D(3))
        self.assertEqual(mass, D(7)/40)
        self.assertLess(abs(stress-D(7)/6), D("1e-24"))

    def test_energy_dilation(self):
        from decimal import localcontext
        with localcontext() as ctx:
            ctx.prec = 90
            x = [[D(int(i == j+1)) for j in range(3)] for i in range(4)]
            y = [[2*v+D("1e6") for v in point] for point in x]
            force, volume = energy_force(x, y, 1, 0, D(6), D(0))
            self.assertEqual(volume, D(1)/6)
            self.assertLess(abs(force-D(7)/6), D("1e-34"))

    def test_translation_and_interface_exclusion(self):
        data = dict(xyz=np.vstack((np.zeros(3), np.eye(3))), solid_tets=np.array([[0, 1, 2, 3]]),
                    representative=np.array([[1, 7]]), interface=np.zeros(4, bool),
                    free_row=np.full((4, 10), -1), previous=np.zeros((4, 10)),
                    solid_displacement=np.full((4, 3), 1e6), solid_acceleration=np.zeros((4, 3)))
        data["free_row"][1, 7] = 0
        p = SimpleNamespace(dt=.1, alpha_f=.7, alpha_m=.8, gamma=.6, wall_beta_over_gamma=.5,
                            solid_young=6., solid_poisson=0., solid_density=3.)
        protocol = SimpleNamespace(residual_atol=2e-12, residual_rtol=2048*np.finfo(float).eps, rhs_sign=1)
        self.assertFalse(replay(data, [0.], [0.], p, protocol, 0)["exceeds"])
        self.assertTrue(replay(data, [0.], [3e-12], p, protocol, 0)["exceeds"])
        for rhs in ([0.], [3e-12]):
            ref = replay(data, [0.], rhs, p, protocol, 0)
            result = wall_check(data, [0.], rhs, p, protocol, 0, ref)
            self.assertEqual(result["exceeds"], ref["exceeds"])
            self.assertGreater(D(result["negative_ratio"]), 1)
            with self.assertRaises(Unavailable):
                wall_check(data, [0.], rhs, p, protocol, 0, dict(ref, signed_error="1"))
        data["interface"][1] = True
        with self.assertRaises(Unavailable):
            replay(data, [0.], [0.], p, protocol, 0)


class PortTest(unittest.TestCase):
    def test_distal_work_and_be_damping(self):
        # pc=3, pd=1, Rd=2 gives Qd=1. Unit C and dt give Q=2.
        r = be_port(2, 3, 11, 2, 4, 2, 1, 1, 1)
        self.assertEqual(r["remote_power"], 1)
        self.assertEqual(r["be_dissipation"], .5)
        for key in ("power_error", "flow_error", "pressure_error"):
            self.assertEqual(r[key], 0)
        self.assertNotEqual(be_port(2, 3, 11, -2, 4, 2, 1, 1, 1)["power_error"], 0)
        with self.assertRaises(ValueError):
            be_port(2, 3, 11, 2, 4, 0, 1, 1, 1)


class HistoryTest(unittest.TestCase):
    def test_free_grid_adjoint(self):
        self.assertEqual(acceleration_weights([Q(1,32)]*4, Q(1,2)),
                         (-11936, 19008, -12096, 3456))
        # BE h=1 gives d1=v1=a1=s1. Average acceleration h=2
        # at rho=1 gives d2 = d1 + 2*v1 + a1 + a2.
        weights = acceleration_weights([1,2], 1)
        for s1, s2 in [(1,0), (0,1), (7,-3)]:
            d2 = 2*s2-s1
            a2 = d2-s1-2*s1-s1
            self.assertEqual(weights[0]*s1+weights[1]*s2, a2)
        for bad in ([], [0], [1,-1]):
            with self.assertRaises(ValueError):
                acceleration_weights(bad, Q(1,2))

    def test_accumulation(self):
        output = variants([1e16, 1., -1e16])
        self.assertEqual(output["forward"], 0.)
        self.assertEqual(output["compensated"], 1.)
        self.assertEqual(output["accurate"], 1.)


class StokesTest(unittest.TestCase):
    def test_constant_pressure_and_pspg(self):
        x = np.vstack((np.zeros(3), np.eye(3)))
        # Local patch with the three wall nodes fixed. The remaining inlet
        # normal row has +p/6 from the volume and -p/6 from the traction.
        faces = [(1, (0,2,3)), (3, (1,2,3))]
        values = np.zeros((4,4))
        values[:,3] = .02
        cells = np.array([[0,1,2,3]])
        r = stokes_residual(x, cells, faces, values)
        self.assertAlmostEqual(r["momentum"], 0)
        self.assertAlmostEqual(r["omitted_load"], .02/6)
        self.assertAlmostEqual(r["reversed_load"], .02/3)
        values[1,3] = .01
        r = stokes_residual(x, cells, faces, values)
        self.assertAlmostEqual(r["pspg"], np.sqrt(2)*.01/24)
        self.assertAlmostEqual(r["sum_pspg"], 0)
        self.assertEqual(r["continuity"], 0)


class FluxTest(unittest.TestCase):
    def test_cover_faults(self):
        faces = dict(lumen_inlet=np.array([[0,2,1]]), lumen_outlet=np.array([[1,2,3]]),
                     lumen_wall=np.array([[0,1,3], [0,3,2]]))
        closed_cover(faces)
        wall = faces["lumen_wall"]
        for bad in (wall[:1], wall[:, ::-1], np.vstack((wall,wall[0]))):
            with self.assertRaises(ValueError):
                closed_cover(dict(faces, lumen_wall=bad))

    def test_surface_volume_and_sweep(self):
        tri = np.array([[0,2,1], [1,2,3], [0,1,3], [0,3,2]])
        x = np.vstack((np.zeros(3), np.eye(3))).astype(np.longdouble)
        dx = x*np.array([1,2,3])
        # V(s) = (1+s)(1+2s)(1+3s)/6, with u=dx and unit time.
        q, sweep, before, after = flux(x, dx, dx, x*0, tri)
        np.testing.assert_allclose(q, [1, 11/3, 3, 0], atol=1e-15)
        self.assertAlmostEqual(before, 1/6)
        self.assertAlmostEqual(after, 4)
        self.assertAlmostEqual(sweep, after-before)
        translation = x*0+1
        q, sweep, before, after = flux(x, translation, translation, x*0, tri)
        np.testing.assert_allclose(q, 0., atol=1e-15)
        self.assertAlmostEqual(sweep, 0.)
        self.assertAlmostEqual(after, before)

    def test_vectorized_flux_against_exact_rational(self):
        x = np.array([[0,0,0], [2,0,0], [0,1,0]], dtype=np.longdouble)
        dx = np.array([[0,0,1], [2,0,1], [0,2,1]], dtype=np.longdouble)
        v = np.array([[0,0,1]]*3, dtype=np.longdouble)
        dv = np.array([[0,0,0], [0,0,1], [0,0,2]], dtype=np.longdouble)
        coeff, *_ = flux(x, dx, v, dv, np.array([[0,1,2]]))
        exact = face_flux(*(z.astype(int).tolist() for z in [x, x+dx, v, v+dv]))
        np.testing.assert_allclose(coeff, list(map(float, exact)), atol=1e-15)


    def test_moving_triangle(self):
        x = [(0,0,0), (2,0,0), (0,1,0)]
        y = [(0,0,1), (4,0,1), (0,3,1)]
        u = [(0,0,1)]*3
        v = [(0,0,1), (0,0,2), (0,0,3)]
        q = face_flux(x, y, u, v)
        self.assertEqual(q, (1,4,5,2))
        reverse = face_flux(x[::-1], y[::-1], u[::-1], v[::-1])
        self.assertEqual(tuple(map(sum, zip(q, reverse))), (0,)*4)
        self.assertEqual(face_flux(x, x, u, u), (1,0,0,0))
        self.assertEqual(face_flux(x, [(a,b,1) for a,b,_ in x], u, u),
                         (1,0,0,0))

    def test_stage(self):
        result = interval_defects(3, 2, [0,4,5,2], 2, Q(2,3))
        self.assertEqual(result["geometry"], 1)
        self.assertEqual(result["raw"], 1+2*(2+Q(5,3)+Q(1,2)))
        self.assertEqual(result["correction"], -2*(Q(4,6)+Q(5,9)+Q(10,108)))
        self.assertEqual(result["corrected"], 1+2*(Q(8,3)+Q(20,9)+Q(16,27)))
        self.assertEqual(interval_defects(0,0,[0,1,0,0],1,1)["correction"], Q(-1,2))
        for dt, stage in [(0,1), (1,2)]:
            with self.assertRaises(ValueError):
                interval_defects(0,0,[0]*4,dt,stage)


if __name__ == "__main__":
    unittest.main()
