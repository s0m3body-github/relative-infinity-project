"""Independent selection and sign checks for common preparation errors."""
import unittest
from . import charge_shift as c


class Preparation(unittest.TestCase):
    def test_slopes(self):
        with c.d.context(60):
            a,b = c.angles(c.D(0))
            # Compare a Q derivative with a centred angle difference.
            # The original decimal forecast remains in charge_shift_first.txt.
            h = c.D("1e-14")
            for x in (a,b):
                direct = (c.d.K(x+h/4)-c.d.K(x-h/4))/(2*h)
                self.assertLess(abs(c.slope(x)-direct),c.D("1e-25"))
            self.assertGreater(c.slope(a),0)
            self.assertLess(c.slope(b),0)

    def test_translation(self):
        with c.d.context(48):
            for h in ("-.001","-.000001",".000001",".001"):
                a,b = c.angles(c.D(h))
                self.assertLess((c.d.K(b)-c.d.K(a))*c.D(h),0)
                self.assertEqual((a-c.D(".6"))*4,c.D(h))

    def test_stationary(self):
        q = c.trial("high_plus_4_equilibrium")
        self.assertAlmostEqual(q["measured"],q["exact"],delta=2.e-8)
        self.assertAlmostEqual(q["charges"][0],2.4001,8)
