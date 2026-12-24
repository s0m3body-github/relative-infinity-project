"""Signs and non-circularity checks for the direction correction."""
import unittest
from . import clock_branch as b


class Branch(unittest.TestCase):
    def test_derivative(self):
        r,A,c,alpha = b.prediction()
        self.assertGreater(A,0.)
        self.assertLess(alpha,0.)
        self.assertAlmostEqual(c+2*r*(r*r-1)*A*alpha,0.,delta=1.e-12)

    def test_finite_step(self):
        row = b.trial("192_0.08")["fine"]
        self.assertLess(row["root"],row["r"])
        self.assertLess(abs(row["adjusted"]),abs(row["straight"]))
        self.assertLess(abs(row["root_delta"]),1.e-11)
