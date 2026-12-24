import unittest
import numpy as np
from . import weighting as w


class Weighting(unittest.TestCase):
    def test_scales(self):
        fac, eq = w.noise(
            np.array(["GBT_LBAND_VEGAS", "GBT_SBAND_VEGAS", "PARKES_H-OH_DFB4_FOLD"])
        )
        np.testing.assert_allclose(fac, [1.0284, 0.9662, 4.8367])
        np.testing.assert_allclose(eq, 10.0 ** np.array([-5.2050, -5.0230, -4.6016]))
        np.testing.assert_allclose(
            w.sigma(np.array([50.045e-6]), np.array(["PARKES_H-OH_CASPSR"])) * 1e6,
            [51.409111],
            atol=0.003,
        )
        with self.assertRaises(KeyError):
            w.noise(["unknown"])

    def test_data(self):
        self.assertEqual(len(w.NOISE), 15)
        operators = w.load()
        for source in ("table", "shared"):
            for k in ("plain", "offset", "F2", "F3", "F4", "printed"):
                self.assertEqual(set(operators[source + k]), set(w.t.load()))
            for case in w.t.load():

                def score(k):
                    return np.sum(operators[source + k][case][13:, -1] ** 2)

                self.assertLessEqual(score("F4"), score("printed") + 1.0e-6)
                self.assertLessEqual(score("F4"), score("F3") + 1.0e-6)
                self.assertLessEqual(score("F3"), score("F2") + 1.0e-6)
