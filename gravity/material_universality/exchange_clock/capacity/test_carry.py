import unittest

import numpy as np
from . import carry as c, integer as prior


class PaidMemory(unittest.TestCase):
    def test_accumulation(self):
        # Four otherwise invisible +1 increments become a visible +4.
        q = np.array([0.])
        for i in range(4):
            q += c.kick(np.array([4.]), .25, 4.)
        self.assertEqual(c.visible(q, 4.)[0], 4)
        self.assertEqual(c.visible(np.array([1.]), 4.)[0], 0.)
        np.testing.assert_array_equal(c.wrap(np.array([9., -9.]), 8.), [-7., 7.])

    def test_map(self):
        rng = np.random.default_rng(411)
        x, y = [rng.integers(-2048, 2048, (64,)).astype(float) for _ in range(2)]
        for a in (True, False):
            p, q = c.shear(x, y, .039, .074, 16., a, 2048.)[:2]
            r, s = c.shear(p, q, -.039, -.074, 16., a, 2048.)[:2]
            np.testing.assert_array_equal(x, r)
            np.testing.assert_array_equal(y, s)
            # Exchange the two channel labels and their orientations.
            p1, q1 = c.shear(y, -x, .039, .074, 16., not a, 2.**24)[:2]
            p0, q0 = c.shear(x, y, .039, .074, 16., a, 2.**24)[:2]
            np.testing.assert_array_equal(q0, p1)
            np.testing.assert_array_equal(-p0, q1)

    def test_control(self):
        u, v = prior.mesh(32, "free", [82])
        z = c.experiment(u, v, 5/16, c.BASE)
        old = prior.experiment(u, v, 5/16)
        for k, rule in enumerate(c.BASE["rules"]):
            if rule[1] == 0:
                pos = prior.RULES.index(rule[0])
                for name in ("signal_error", "power", "coherent", "broken", "flux"):
                    np.testing.assert_allclose(z[name][:, k], old[name][:, pos, [0,2,3,4,5]],
                                               atol=1.e-13, rtol=1.e-12)
        self.assertEqual(z["rewind"][:, 2:].max(), 0.)
        self.assertGreater(z["hidden"][:, 3].max(), 0.)
        self.assertEqual(z["wraps"].max(), 0)
        with self.assertRaises(ValueError):
            c.reduce([], c.BASE)
