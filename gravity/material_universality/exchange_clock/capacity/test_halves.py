import unittest

import numpy as np
from . import carry as c, halves as h


class Paired(unittest.TestCase):
    def test_constant_donor(self):
        z = np.arange(-100, 101)/32
        a, b = h.split(z)
        np.testing.assert_array_equal(a+b, np.rint(2*z))
        np.testing.assert_array_equal(a, -h.split(-z)[0])
        np.testing.assert_array_equal(b, -h.split(-z)[1])

    def test_reverse(self):
        u, v = c.mesh(32, "free", [82, 91])
        cfg = h.setup(u, v, h.CONFIG)
        z = c.experiment(u, v, 5/16, h.CONFIG)
        self.assertEqual(z["rewind"][:, 2:].max(), 0.)
        self.assertEqual(z["wraps"].max(), 0.)
        self.assertLess(z["signal_error"][:, 3:, -1].max(), 1.e-6)
        for k in ("flux", "signal_error", "coherent", "power"):
            np.testing.assert_allclose(z[k][:, :3], c.experiment(u, v, 5/16, c.BASE)[k][:, :3],
                                       atol=1.e-13)
        self.assertEqual(cfg["units"][0].shape[2], len(cfg["rules"])-1)
        self.assertGreater(abs(z["signed"][:, 3]-z["signed"][:, 4]).max(), .0001)
