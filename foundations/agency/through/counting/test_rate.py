from unittest import TestCase
from math import log2,cos,pi
from .rate import layout, envelope, block_loss, loss


class Rate(TestCase):
    def test_rounding(self):
        for n in range(1,30):
            for b in range((n+1)//2):
                counts = layout(n,b)
                self.assertEqual(sum(m*k for m,k in counts),n)
                self.assertEqual(sum(k for m,k in counts),n-2*b)
                self.assertTrue(all(m%2==1 and k>0 for m,k in counts))

    def test_old_endpoints(self):
        for n in (1,3,7,31,1023):
            m = (n+1)//2
            j = envelope(n,m-1)
            self.assertAlmostEqual(j["serial_bits"],-2*m*log2(cos(pi/(4*m))))
            self.assertGreaterEqual(j["serial_bits"]+1e-12,j["necessary_bits"])

    def test_zero_allowance(self):
        for n in (1,2,7,16):
            row = envelope(n,0)
            for key in ("serial_bits","ball_bits","necessary_bits"):
                self.assertAlmostEqual(row[key],n)
        self.assertAlmostEqual(loss(1,2),1)

    def test_balanced(self):
        for a in range(1,39,2):
            for b in range(a+4,53,2):
                self.assertLess(block_loss(a+2)+block_loss(b-2),block_loss(a)+block_loss(b))
