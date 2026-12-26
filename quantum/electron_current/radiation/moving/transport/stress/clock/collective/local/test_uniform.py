"""A displaced zero with constant K/C, plus unsupported material."""
import unittest
from . import uniform as u


class ConstantSpring(unittest.TestCase):
    def test_self_consistency(self):
        s = u.Adaptive("local", "free", 1, 8)
        row = s.design()
        self.assertLess(row["unsupported"], 0.)
        self.assertGreater(row["floor"], 0.)
        # This is the scale of the independently integrated static reaction.
        self.assertTrue(-4e-5 < row["unsupported"] < -1e-6)
        self.assertGreater(abs(row["shift"]), 1e-10)
        self.assertGreater(row["spread"], 1e-9)
        self.assertLess(row["residual"], 1e-9)
        self.assertLess(s.evolve("profile")["leak"], 1e-8)

    def test_transfer(self):
        a = u.Adaptive("internal", "shared", 1, 8)
        b = u.Adaptive("local", "shared", 0, 8)
        a.design()
        b.design()
        self.assertNotEqual(a.mean, b.mean)
        self.assertGreater(a.transfer(b.mean)["leak"], a.evolve("profile")["leak"])
