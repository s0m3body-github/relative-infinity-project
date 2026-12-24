"""Fig. 4a is a two-cycle endpoint, distinct from the six-cycle regression."""
import unittest

import numpy as np


class SpeedReadout(unittest.TestCase):
    def test_graph(self):
        from . import two
        self.assertEqual(len(two.BARS), 9)
        for period in two.BARS:
            point = two.point(period)
            self.assertAlmostEqual(point["x_ms"], float(period), delta=.05)
            self.assertTrue(.09 < point["sigma"] < .14)
        self.assertAlmostEqual(two.point("2.5")["mean"], .51, delta=.01)
        self.assertAlmostEqual(two.point("5")["mean"], .56, delta=.01)

    def test_two_cycle_endpoint_and_sign(self):
        from . import two
        report = two.compare([.85, .92], two.point("2.5"))
        self.assertAlmostEqual(report["prediction"], .46)
        self.assertLess(report["residual"], 0)
        with self.assertRaises(ValueError):
            two.compare([.85], two.point("2.5"))

    def test_per_momentum_normalization_would_be_wrong(self):
        from . import two
        data = dict(moment=[[1, 2], [6, 12]], signal=[[1, 1], [3, 3]],
                    initial_moment=[[0, 0], [0, 0]], initial_signal=[[1, 1], [1, 1]],
                    position=[[1, 2], [2, 4]])
        result = two.read({k: np.array(v) for k, v in data.items()}, "four")
        np.testing.assert_allclose(result, [1.75, 3.5])

    def test_independent_integrator_and_reset(self):
        from . import two, band
        from .. import spectral
        raw = band.block("fast", 2.5, 2, 5, 256, band.nodes(8))
        direct = spectral.solve("fast", 2.5, 2, 5, 8, 256, "gauss")
        out = two.read(raw, "wave")
        np.testing.assert_allclose(out, direct["position"], atol=2e-10)
        self.assertAlmostEqual(raw["reset"][:, 1].mean()/2, out[0])
        self.assertGreater(abs(out[1]/2 - out[0]), 1e-4)
