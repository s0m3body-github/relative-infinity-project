"""Predictions from the local Bethe residual, before launching the packet study."""
import unittest
import numpy as np
from . import energy_filter as f
from . import node as b


class Residual(unittest.TestCase):
    def test_expression(self):
        for k in ((1.6, -.9, -.7), (1.3, -.4, .6), (2.1, -1.35, -1.2)):
            for u in (-2, 1, 3):
                for kind in f.LAWS:
                    z = f.local(k, u, kind)
                    self.assertLess(z["error"], 1e-10)
                    self.assertLess(z["elsewhere"], 1e-10)

    def test_orders(self):
        for e in (-2.2, -2., -1.8):
            self.assertAlmostEqual(f.residual(e, 0, -2, "shift"), 2*(e+2)/(e-2))
            self.assertAlmostEqual(f.residual(e, 0, -2, "hop"), (e+2)**2/(e-2))

    def test_generator(self):
        for kind in f.LAWS:
            self.assertLess(f.direct(14, kind), 1e-10)

    def test_odd(self):
        a = f.packet(64, 5, -2, .12, True)[0]
        x = f.propagate(a, "hop", [7.])[0][0]
        y = b.evolve(a, b.potential(64, "plain"), [7.])[0][0]
        self.assertLess(np.linalg.norm(x-y), 1e-11)
