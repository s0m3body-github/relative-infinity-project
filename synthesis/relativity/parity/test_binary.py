import unittest
import numpy as np
from . import binary as b


class Binary(unittest.TestCase):
    def test_timing(self):
        for cal in b.calibrations():
            quadratic = b.quadratic(cal)
            for x in (-7.92, -9.6):
                self.assertAlmostEqual(
                    np.polyval(quadratic, x),
                    b.ec.evaluate(cal, x * 1e-12, 0)["joint_square"],
                    places=9,
                )
        self.assertIsNone(b.interval(b.calibrations()[1]))
        self.assertLess(b.interval(b.calibrations()[0])[0], -9.53)

    def test_matched_reference(self):
        geometry = np.array([[0.262, 0.505, 0.0371, 0.0142, 84.4]])
        for name in b.MATERIAL:
            models = b.MATERIAL[name]
            rates, feedback = b.power(geometry, name)
            for s in (0.0, 0.6, 1.0):
                expected = b.c.orbits.reading(b.P, *geometry[0, :4], s, models)
                for key, law in [
                    ("gr", "reference"),
                    ("junction-spectrum", "candidate"),
                ]:
                    self.assertAlmostEqual(
                        rates[key][0] / (1 - feedback[0] * s),
                        1e12 * expected[law],
                        places=8,
                    )

    def test_observation(self):
        z = b.optical("roche")
        self.assertEqual(len(z), 405)
        self.assertEqual(sum(f.startswith("optical_K2/") for f, g in z), 200)
        self.assertEqual(len(b.photometry("roche")["free"]["signed"]), 157)
        self.assertEqual(len(b.box("brown", 0)), 8192)
        with self.assertRaises(ValueError):
            b.combine([])
