"""Preserve the original pulse and two layers when its duration is unchanged."""
import unittest
import numpy as np
from .push import Trial, layers, ledger
from .phase import pair
from .duration import start


class Longer(unittest.TestCase):
    def test_baseline(self):
        for kind in ("right", "left", "linear", "plus", "minus"):
            c = Trial(8, g=3 if kind in ("plus", "minus") else 10)
            before, now = pair(c, kind) if c.g == 3 else layers(Trial(8, mode=kind))[1:]
            x, first, last = start(c, kind)
            for u, v in zip(before+now, first+last):
                np.testing.assert_allclose(u, v, atol=1e-14)
            self.assertEqual(len(x), len(now[0]))

    def test_fixed_energy(self):
        for d in (112, 224, 448):
            c = Trial(16, length=d)
            x, first, last = start(c, "right")
            self.assertGreater(-x[0], 2*d+132)
            self.assertLess(abs(ledger(c, first, last)["light"]-c.energy), .001)
            self.assertFalse(any(last[1][x >= -20]))
