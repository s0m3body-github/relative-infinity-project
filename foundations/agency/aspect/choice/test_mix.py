import unittest
import numpy as np
from . import mix as m
from . import gain as g
from . import study as s


class Mixture(unittest.TestCase):
    def test_scales(self):
        for delay in s.DELAYS:
            rows = m.calibrate(delay, "mark")
            expected = s.transfer()[delay]
            for i, row in enumerate(rows):
                self.assertAlmostEqual(row["distance"], expected["transfer"][i]["distance"])
                self.assertAlmostEqual(row["observed"], expected["transfer"][i]["effect"])
                self.assertAlmostEqual(row["fitted"]/m.SCALE,
                                       expected["models"]["separate"]["gain"][i], delta=.000006)
        self.assertEqual(m.depth("side", 15, False), 19)
        self.assertEqual(m.depth("side", 15, True), 21)

    def test_limits(self):
        data = list(g.records("T2"))
        for model in ("fixed", "side", "middle"):
            coefs = m.encoded(data, "T2", model, (0,), 72, 1000)
            raw = g.coefficients(g.build(data, "mark", (0,)), 72, 1000)
            a, b = [v["fitted"] for v in m.calibrate("T2", "mark")]
            np.testing.assert_array_equal(coefs.sum(axis=1), raw @ [m.SCALE, a, b])
            if model == "fixed":
                raw = g.coefficients(g.build(data, "center", (0,)), 72, 1000)
                c, d = [v["fitted"] for v in m.calibrate("T2", model)]
                np.testing.assert_array_equal(coefs[:, 0], raw @ [m.SCALE, c, d])
