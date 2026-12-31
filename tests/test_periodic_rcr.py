"""Run with python tests/test_periodic_rcr.py (NumPy only)."""

import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"scripts"))
from fsi_1d.periodic import Ports, coupling, diagnose, shifted_cycle, update


class PeriodicTest(unittest.TestCase):
    def setUp(self):
        models = [dict(tag=tag, proximal_resistance=1.e7, distal_resistance=rd,
                       compliance=c, distal_pressure=500., initial_capacitor_pressure=9500.)
                  for tag, rd, c in [(7, 1.e9, 4.e-9), (3, 2.e8, 2.e-9)]]
        self.o = Ports(dict(fsi=dict(dt=.25, inlet=dict(flow_rate=dict(period=1.)),
                                     domains=dict(rcr_outlets=models), svfsi_time_integration=True,
                                     rcr_integration="endpoint_linear")))
        self.t = np.arange(5)/4
        self.q = np.array([[1, 3], [3, -2], [1, 8], [0, 1], [1, 3]])*1e-5

    def test_steady_and_ramp(self):
        o, t = self.o, self.t
        q = np.tile(self.q[0], (len(t), 1))
        np.testing.assert_allclose(o.periodic(t, q), o.pd+o.rd*q[0])
        slope = self.q[1]-q[0]
        y = o.march(t, q+t[:, None]*slope, o.pc)
        exact = (o.pd + o.rd*(q[0]+slope*(1-o.tau)) +
                 (o.pc-o.pd-o.rd*(q[0]-slope*o.tau))*np.exp(-1/o.tau))
        np.testing.assert_allclose(y[-1], exact, atol=1e-8)

    def test_phase_and_backflow(self):
        t, q, o = self.t, self.q, self.o
        a = o.march(t, q, o.periodic(t, q))
        x, y = shifted_cycle(o, t[1:], q[1:], 1.25)
        np.testing.assert_allclose(o.periodic(x, y), a[1])
        x, y = shifted_cycle(o, t, q, .125)
        np.testing.assert_allclose(o.march(x, y, o.periodic(x, y))[1], a[1])
        self.assertLess(y[1, 1], 0.)

    def test_uncoupled_end_correction(self):
        o = self.o
        alpha = np.exp(-1/o.tau)
        drift = np.array([11., -16.])
        dx, _ = coupling(np.diag(alpha), drift, 1., 1e4)
        np.testing.assert_allclose(dx, alpha*drift/(1-alpha))

    def test_joint_map(self):
        j = np.array([[.45, .13], [.17, .58]])
        target, x = np.array([10., 20.]), np.array([10., -10.])
        end = target+j@(x-target)
        dx, _ = coupling(j, end-x, 1., 1e3)
        np.testing.assert_allclose(end+dx, target)
        limited, _ = coupling(j, end-x, .8, 2.)
        np.testing.assert_allclose(limited, dx*(2/max(abs(dx))))
        for bad in (np.eye(2), np.zeros((3, 2)), j*np.nan):
            with self.assertRaises(ValueError):
                coupling(bad, end-x, 1., 10.)

    def test_replay_and_update(self):
        o, q, t = self.o, self.q, self.t
        pc = o.march(t, q, o.pc)[1:]
        h = dict(step=np.arange(1, 5), time=t[1:], accepted_dt=np.diff(t))
        for i, tag in enumerate(o.tags):
            h[f"rcr_tag_{tag}"] = np.full(4, tag)
            h[f"endpoint_capacitor_pressure_{tag}"] = pc[:, i]
            h[f"endpoint_rcr_flow_{tag}"] = q[1:, i]
            h[f"endpoint_rcr_pressure_{tag}"] = pc[:, i] + o.rp[i]*q[1:, i]
        h = np.rec.fromarrays(list(h.values()), names=list(h))
        report = diagnose(o, h, o.pc, q[0])
        response = dict(signature=o.signature(), J=np.diag(1-o.b))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/"update.txt"
            update(o, report, response, 1., 1e6, path)
            np.testing.assert_allclose(report["next_Pc_Pa"], o.periodic(t, q))
            self.assertEqual(len(path.read_text().splitlines()), 3)
            with self.assertRaises(ValueError):
                update(o, report, dict(response, signature={}), 1., 1e6, path)
        for rows, p in ((h[1:], o.pc), (h, o.pc+2)):
            with self.assertRaises(ValueError):
                diagnose(o, rows, p, q[0])

    def test_bad_seam(self):
        for times in ([0., .25, .5, .75, .99], [0., .25, .25, .75, 1.]):
            with self.assertRaises(ValueError):
                shifted_cycle(self.o, times, self.q, 0.)
        with self.assertRaises(ValueError):
            self.o.periodic(self.t, self.q[::-1]+self.t[:, None])


if __name__ == "__main__":
    unittest.main()
