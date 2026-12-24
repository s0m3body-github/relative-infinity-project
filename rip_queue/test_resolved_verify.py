"""Cross-check the spin and angular totals against independently rebuilt events."""

import unittest
import numpy as np
from . import resolved_verify as rv


class Verify(unittest.TestCase):
    def test_equal_counts(self):
        pair = np.array([0.4, 0.15])
        y = rv.da.ar.f.spin.asymmetry(*pair)
        v = {"pair": pair, "asymmetry": y}
        self.assertEqual(rv.cross(v, v), 0.0)
        with self.assertRaises(AssertionError):
            rv.cross(v, dict(pair=pair * 2, asymmetry=y))
