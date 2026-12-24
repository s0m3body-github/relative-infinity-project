import unittest

import numpy as np
from . import carry as c, stagger as s


class Counter(unittest.TestCase):
    def test_registration(self):
        for size in (4, 16, 256):
            levels = s.mark(np.arange(size), size)
            for x in (.0625, -.0625, 1.7, -1.7):
                self.assertLessEqual(abs(s.disperse(x, levels).sum()-size*x), .500001)
            np.testing.assert_array_equal(s.disperse(-1.7, levels), -s.disperse(1.7, levels))

    def test_fixed_sites(self):
        u, v = c.mesh(32, "free", [6, 32])
        a = c.experiment(u, v, .125, s.CONFIG)
        self.assertEqual(a["rewind"][:, 2:].max(), 0.)
        self.assertEqual(a["wraps"].max(), 0.)
        b = c.experiment(u, v, .125, c.BASE)
        for k in ("power_bias", "signal_error", "flux"):
            np.testing.assert_allclose(a[k][:, :3], b[k][:, :3], atol=2.e-13)
        self.assertGreater(a["signal_error"][:, 6].max(), 0.)
        self.assertGreater(abs(a["signed"][:, 6]-a["signed"][:, 7]).max(), .0001)
        cfg = s.setup(u, v, s.CONFIG)
        self.assertEqual(cfg["range"][0, 0, 3, 0, 0, 0], 1/16)
