import unittest
import numpy as np
from . import channels as c, tracks as t


class Channels(unittest.TestCase):
    def test_derivatives(self):
        day = np.array([0, -365.25, 365.25])
        a = (day + c.EPOCH - 58499) * 86400
        X = np.array([-a / 46, -(a**2) / 92, [0.002, 0.001, 0.004]]).T
        spin, dm = c.variations({"d": X, "names": ["F0", "F1", "DM"]})
        np.testing.assert_allclose(dm[:, 0], [0, -0.001, 0.004], atol=1e-14)
        np.testing.assert_allclose(dm[:, 1], [0, 0.0005, 0.002], atol=1e-14)
        np.testing.assert_allclose(
            spin[:, 0], -((day * 86400) ** 3) / (6 * 46), atol=1e-10
        )
        np.testing.assert_allclose(
            spin[:, 2], -((day * 86400) ** 5) / (120 * 46), atol=1e-10
        )

    def test_retained_fit(self):
        profiles = c.load()
        for key in t.load():

            def floor(r):
                return np.sum(r[13:, -1] ** 2)

            before = floor(t.load()[key])
            free = floor(profiles["combined"][key])
            for k in ("spin", "dispersion", "offset", "smooth"):
                self.assertLessEqual(floor(profiles[k][key]), before + 1e-6)
                self.assertGreaterEqual(floor(profiles[k][key]), free - 1e-6)
            self.assertLessEqual(free, floor(profiles["printed"][key]) + 1e-6)

    def test_paired(self):
        from . import chromatic as c, refit as f

        p = f.grid(2, 5)
        I = lambda m: m * 0 + 1.425
        pairs = c.compare(p, "alternate", I, 13.85, 5)
        a = f.trial(p, "alternate", I, 13.85, "moving", 5)
        self.assertEqual(pairs["historical"]["counts"]["main"], a["counts"]["main"])
        self.assertEqual(
            pairs["historical"]["prior"], list(a["prior"]["scores"].values())
        )
        self.assertGreater(pairs["combined"]["prior"][5], 40)
        with self.assertRaises(ValueError):
            c.reduce([])
