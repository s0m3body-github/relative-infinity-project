"""Protect the signs, shared calibration, and distinction from the range decision."""
import unittest
from . import matched as m


class Matched(unittest.TestCase):
    def test_both_directions_at_a_common_correction(self):
        y = dict(standard=-4., direct=-4., stored=-3.5)
        for correction, expected in ((-1.25, "stored_only"), (0., "both"),
                                     (.75, "gr_only"), (1., "unresolved"), (2., "neither")):
            z = m.score(y, correction, -4., [-5., -3.], 1.e-6)
            self.assertEqual(z["decision"], expected)
            self.assertEqual(z["residual"]["stored"], correction+.5)

    def test_nonconstant_projected_axis_and_bounds(self):
        a, b = m.b.AXES[:2]
        sd = m.b.AXIS_SD[1]
        x = m.axis(-1.247782)
        self.assertLess(b-2*sd, x)
        self.assertLess(x, b)
        self.assertLess(abs(m.b.double_reference(a, x, *m.b.AXES[2:])+1.247782), 1.e-9)
        with self.assertRaises(ValueError):
            m.axis(-2.)

    def test_fixed_circular_control(self):
        self.assertEqual(m.r.world.Orbit(1., 2., 1000.).power_ratio(), 1.)
        for case in ("j0348-spectrum-decay", "j0651-quarter-stellar-clock"):
            row = m.ROWS[case]
            self.assertTrue(row["range"]["reduced"])
            self.assertFalse(row["central"]["reduced"]["inside"])
