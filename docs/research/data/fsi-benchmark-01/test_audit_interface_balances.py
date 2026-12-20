import unittest

import numpy as np

from audit_interface_balances import interval_balance


class EndpointBalanceTest(unittest.TestCase):
    def test_expanding_tetrahedron_with_cubic_boundary_flux(self):
        reference = np.vstack((np.zeros(3), np.eye(3)))
        deformed = 2 * reference
        faces = {"boundary": (None, np.array([[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]]), None)}
        dt = 0.2
        volume_change = 7 / 6
        sweep = (deformed - reference) / dt
        stationary_on_mesh = interval_balance(reference, deformed, sweep, sweep, volume_change, dt, faces)
        self.assertAlmostEqual(stationary_on_mesh["outward_mesh_swept_volume"]["boundary"], volume_change)
        self.assertAlmostEqual(stationary_on_mesh["outward_relative_fluid_volume"]["boundary"], 0)
        self.assertAlmostEqual(stationary_on_mesh["volume_change_minus_mesh_sweep"], 0)

        accelerating = interval_balance(reference, deformed, np.zeros_like(reference), 2 * sweep,
                                        volume_change, dt, faces)
        self.assertAlmostEqual(accelerating["outward_relative_fluid_volume"]["boundary"], 1 / 4)
        self.assertAlmostEqual(accelerating["volume_change_plus_relative_fluid_volume"], 17 / 12)


if __name__ == "__main__":
    unittest.main()
