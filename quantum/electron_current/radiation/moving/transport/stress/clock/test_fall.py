"""The local mass and the moving dispersion have separate tests."""
import unittest
from .packets import hold, release


class FallTest(unittest.TestCase):
    def test_opposite_slopes(self):
        self.assertAlmostEqual(hold(.01, 2)["R"], 1., delta=1e-5)
        frozen = hold(.01, 0)
        self.assertAlmostEqual(frozen["R"], -.99997916, delta=1e-5)
        self.assertLess(frozen["force_error"], 1e-5)

    def test_release(self):
        row = release(.01, 0, 64, 256)
        self.assertAlmostEqual(row["alpha"][0], 1.00073620, delta=.0003)
        self.assertLess(row["alpha"][1]-row["alpha"][0], -.0014)
        self.assertLess(row["conservation"], 1e-8)
