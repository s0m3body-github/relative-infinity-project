"""Cross-check the weak common-source calculation with independent observables."""
import unittest
from . import shared_shift as s


class Weak(unittest.TestCase):
    def test_self(self):
        for a in s.d.ANG:
            y = s.kernel((a,),a,160)
            self.assertAlmostEqual(y[0],s.d.H(a),delta=1.e-9)
            self.assertAlmostEqual(y[1],-2*s.np.sin(a)*s.d.moments.K(a),delta=1.e-8)

    def test_equal_shapes(self):
        y = s.difference((.6,.6),120)
        self.assertTrue(all(v==0. for v in y))

    def test_matched(self):
        a,b = [s.difference(s.d.TYPES[k],160) for k in ("AB","AC")]
        self.assertGreater(abs(a[1]),.5)
        self.assertLess(abs(b[1]),1.e-8)
        self.assertGreater(abs(b[2]),.1)
