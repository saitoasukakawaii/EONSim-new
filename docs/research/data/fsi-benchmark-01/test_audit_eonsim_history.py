import math
import unittest

from audit_eonsim_history import check_clock


class PipeClockTest(unittest.TestCase):
    def test_native_last_increment(self):
        previous = 0.0079000000000000008
        dt = 9.9999999999999395e-05
        self.assertNotEqual(dt, 1e-4)
        check_clock(80, 0.008, dt, previous, 0.0)
        with self.assertRaises(ValueError):
            check_clock(80, 0.008, 1e-4, previous, 0.0)

    def test_wrong_endpoint_or_shortened_interior_step(self):
        for time, dt in [(math.nextafter(0.0001, 1), 0.0001), (0.0001, 0.00005)]:
            with self.subTest(time=time, dt=dt), self.assertRaises(ValueError):
                check_clock(1, time, dt, 0.0, 0.0)

    def test_seventh_output_precedes_compensated_update(self):
        previous = correction = 0.0
        for step in range(1, 7):
            previous, correction = check_clock(step, previous + 1e-4, 1e-4, previous, correction)
        updated, _ = check_clock(7, 0.0007000000000000001, 1e-4, previous, correction)
        self.assertEqual(updated, 0.0007)


if __name__ == "__main__":
    unittest.main()
