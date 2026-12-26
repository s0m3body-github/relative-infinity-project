"""Coupling, disconnection, pinning and level response are separately falsifiable."""
import unittest
import numpy as np
from . import medium as m


class ScaleMotion(unittest.TestCase):
    def test_graph_nullity_and_normalization(self):
        for n in (1, 2, 3):
            sample = m.preparation(n, "local")
            for name, count in (("locked", 1), ("unequal", 1), ("cut", 2), ("pin", 0)):
                run = m.scan(sample, name)
                self.assertEqual(run["nullity"], count)
                if count == 1:
                    np.testing.assert_allclose(run["residue"], 1., atol=1e-7)
                if count == 0:
                    np.testing.assert_allclose(run["residue"], 0., atol=1e-12)

    def test_omit_the_binding_response(self):
        s = m.preparation(3, "internal")
        self.assertGreater(m.scan(s, "frozen")["pole_error"], .01)
        self.assertGreater(m.scan(s, "cut")["pole_error"], .01)
        self.assertLess(m.scan(s, "locked")["pole_error"], 1e-5)

    def test_force_from_differentiating_the_green_function(self):
        s = m.preparation(2, "internal")
        trial = m.scan(s, "locked")
        self.assertLess(trial["force_error"], 1e-7)
        self.assertLess(trial["reciprocal"], 1e-10)
        self.assertLess(m.probe(s, 1)["error"], 1e-6)
