"""Analytic checks for harmonic initialization. Run with python tests/test_fsi_motion.py."""
from pathlib import Path
import sys
import unittest

import numpy as np
from scipy.integrate import trapezoid

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from fsi_1d.pulsatile import womersley, radial_motion, wall_motion, nodal_normals


class InitialMotionTest(unittest.TestCase):
    def test_steady(self):
        s = np.linspace(0., 1., 101)
        u = womersley(np.full((1, 128), 3.e-5), [.01], s, 1.)
        np.testing.assert_allclose(u[0], 2*3.e-5/(np.pi*.01**2)*(1-s*s))

    def test_flux_and_phase(self):
        t = np.arange(256)/256.
        r = np.array([.004, .016])
        q = np.vstack([1.e-6+3.e-5*np.sin(2*np.pi*t), -5.e-6+2.e-5*np.cos(6*np.pi*t)])
        s = np.linspace(0., 1., 8001)
        for j in (0, 37, 192):
            u = womersley(np.roll(q, -j, axis=1), r, s, 1., harmonics=4)
            self.assertTrue(np.all(u[:, -1] == 0))
            np.testing.assert_allclose(2*np.pi*r*r*trapezoid(u*s, s, axis=1), q[:, j], atol=2e-11)

    def test_area_rate(self):
        t = np.arange(128)/128.
        r = .01+.0004*np.sin(2*np.pi*t)+.0003*np.cos(4*np.pi*t)
        v, a = radial_motion(np.pi*r[None, :]**2, 1.)[0]
        self.assertAlmostEqual(v, .0004*2*np.pi, places=12)
        self.assertAlmostEqual(a, -.0003*(4*np.pi)**2, places=11)

    def test_signed_wall_flux(self):
        x = np.eye(3)
        f = np.array([[0, 1, 2]])
        fixed = np.array([True, False, False])
        v, a, _ = wall_motion(x, f, fixed, np.ones((3, 2)), -3.e-6, np.ones(3))
        self.assertTrue(np.all(v[0] == 0) and np.all(a[0] == 0))
        self.assertAlmostEqual(np.sum(nodal_normals(x, f)*v), -3.e-6, places=14)
        with self.assertRaises(ValueError):
            wall_motion(x, f, ~np.zeros(3, bool), np.ones((3, 2)), 0., np.ones(3))

    def test_invalid_history(self):
        with self.assertRaises(ValueError):
            radial_motion(np.zeros((2, 512)), 1.)
        with self.assertRaises(ValueError):
            womersley(np.ones((1, 12)), [.01], [.5], 1.)


if __name__ == "__main__":
    unittest.main()
