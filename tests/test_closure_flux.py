import unittest
from fractions import Fraction as Q

from scripts.workflow.closure_flux import face_flux, interval_defects


class FluxTest(unittest.TestCase):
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
