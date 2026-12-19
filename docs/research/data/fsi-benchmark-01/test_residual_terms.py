import unittest

import numpy as np

from residual_terms import AF, AM, GAMMA, Stage, face_terms, interpolate_stage, volume_terms
from spatial_velocity import element_energy, face_neighbors


SWAP = [1, 0, 2, 3]
X = np.array([[0, 0, 0], [2, 0, 0], [0, 3, 0], [0, 0, 4]], dtype=float)


def evaluate_both(stage):
    permuted = Stage(*(getattr(stage, key)[SWAP] for key in ("x", "u", "p", "a", "w")))
    s, sd = volume_terms(permuted, "svfsi", 1e-4)
    e, ed = volume_terms(stage, "eonsim", 1e-4)
    return [({key: data[SWAP] for key, data in s.items()}, sd), (e, ed)]


class ResidualTests(unittest.TestCase):
    def test_constant_pressure_balances_uniform_outward_pressure(self):
        u = np.tile([5.0, -2.0, 0], (4, 1))
        pressure = 7
        stage = Stage(X, u, np.full(4, pressure), np.zeros_like(X), u)
        for terms, _ in evaluate_both(stage):
            for key, data in terms.items():
                if key != "pressure":
                    np.testing.assert_allclose(data, 0, rtol=0, atol=1e-15)
            balanced = terms["pressure"].copy()
            for i in range(4):
                face = [a for a in range(4) if a != i]
                boundary, _ = face_terms(X, u, u, face, "lumen_inlet", pressure)
                balanced += boundary["traction"]
            np.testing.assert_allclose(balanced, 0, atol=1e-14, rtol=0)

    def test_affine_field_mass_and_gradients(self):
        G = np.array([[1, 2, 0], [0, -3, 0], [0, 1, 5]], float)
        grad_p = np.array([3, 4, 5])
        a = np.tile([4.0, -2.0, 8.0], (4, 1))
        volume = 4
        grad = np.vstack(([-1/2, -1/3, -1/4], np.diag([1/2, 1/3, 1/4])))
        stage = Stage(X, X @ G.T + 0.5, X @ grad_p + 2, a, np.zeros_like(X))
        expected = {
            "inertia": volume / 4 * a,
            "convection": volume / 20 * (stage.u + stage.u.sum(axis=0)) @ G.T,
            "viscosity": volume * 0.04 * grad @ (G + G.T),
            "pressure": -volume * stage.p.mean() * grad,
        }
        for terms, diag in evaluate_both(stage):
            for key, result in expected.items():
                np.testing.assert_allclose(terms[key][:, :3], result, rtol=2e-15, atol=2e-15)
            np.testing.assert_allclose(terms["divergence"][:, 3], 3)
            np.testing.assert_allclose(diag["grad_velocity"], G)
            np.testing.assert_allclose(diag["grad_pressure"], grad_p)
        (s, _), (e, _) = evaluate_both(stage)
        self.assertGreater(np.linalg.norm(s["vms_tau_b"]), 0)
        np.testing.assert_array_equal(e["vms_tau_b"], 0)

    def test_moving_grid_stages_and_backflow(self):
        dt = 1e-4
        at_wall = np.array([True, False, True, False])
        gamma_m = np.where(at_wall, 2/3, 5/6)[:, None]
        beta_m = np.where(at_wall, 49/144, 4/9)[:, None]
        a_u = np.array([[0, 1, 2], [3, 1, 2], [0, 3, 0], [4, 2, 3]], float)
        a_w = 2 * a_u
        history = {k: np.zeros((4, 7)) for k in ("Y", "A", "D")}
        old = {k: v.copy() for k, v in history.items()}
        history["A"][:, :3] = a_u
        history["A"][:, 4:] = a_w
        history["Y"][:, :3] = GAMMA * dt * a_u
        history["Y"][:, 4:] = gamma_m * dt * a_w
        history["D"][:, 4:] = beta_m * dt**2 * a_w
        stages = [interpolate_stage(X, old, history, dt, at_wall, model) for model in ("svfsi", "eonsim")]
        for stage in stages:
            np.testing.assert_allclose(stage.a, AM * a_u, rtol=2e-15)
            np.testing.assert_allclose(stage.w, AF * gamma_m * dt * a_w, rtol=2e-15)
            np.testing.assert_array_equal(stage.x, X + AF * history["D"][:, 4:])
        # On the bottom face n=-e_z. Relative inflow with speed 2 activates backflow.
        u = np.tile([3., 0., 5.], (4, 1))
        w = np.tile([1., 0., 3.], (4, 1))
        for face in ([0, 1, 2], [0, 2, 1]):
            terms, diagnostics = face_terms(X, u, w, face, "lumen_inlet", pressure=7)
            np.testing.assert_array_equal(diagnostics["outward_normal"], [0, 0, -1])
            np.testing.assert_allclose(terms["traction"][:3, :3], np.tile([0, 0, -7], (3, 1)))
            np.testing.assert_allclose(terms["backflow"][:3, :3], np.tile([0.8, 0, 0.8], (3, 1)))
            np.testing.assert_array_equal(terms["backflow"][3], 0)

    def test_mass_energy_and_shared_face(self):
        tets = np.array([[0, 1, 2, 3], [0, 2, 1, 4]])
        points = np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1], [0, 0, -1]])
        np.testing.assert_allclose(element_energy(points[:, :1], tets, np.array([1/6, 1/6])), [1/60] * 2)
        np.testing.assert_array_equal(face_neighbors(tets), [[-1, -1, -1, 1], [-1, -1, -1, 0]])


if __name__ == "__main__":
    unittest.main()
