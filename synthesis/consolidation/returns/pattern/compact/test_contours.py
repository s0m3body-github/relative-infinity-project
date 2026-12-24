"""Elementary checks for fixed-point transfer, gap factors and signed contour counts."""
import unittest
from . import contours as c


class Contours(unittest.TestCase):
    def test_exp(self):
        for z, value in (((0,0), c.ONE), ((-c.S,0), (367879441171442321595523,0))):
            a,b = c.exp_small(z)
            self.assertLess(max(abs(a-value[0]),abs(b-value[1])),1000)
        self.assertEqual(c.bump(4,1), 0)
        self.assertEqual(c.bump(-13,10), c.bump(13,10))

    def test_hilbert_geometry(self):
        square = [(1,-1),(1,1),(-1,1),(-1,-1),(1,-1)]
        self.assertEqual(c.winding(square),1)
        self.assertEqual(c.winding(square[::-1]),-1)
        self.assertEqual(c.winding([(x+3,y) for x,y in square]),0)
        self.assertEqual(c.margin([(5,6),(5,-1),(11,6),(9,-1)]), 5)
        self.assertLessEqual(c.margin(square),0)

    def test_transfer_at_zero(self):
        # At a=h=0 and opposite outer sign the three commuting rotations cancel.
        a,b = c.coefficients(0,0)
        self.assertLess(abs(a[0]-b[0]-c.S),c.S//10000)
        self.assertEqual(a[1]-b[1],0)
        self.assertTrue(c.normalization()["verified"])

    def test_conjugate(self):
        a,b = c.coefficients(241,70)
        x,y = c.coefficients(241,-70)
        for left,right in ((a,x),(b,y)):
            self.assertLess(abs(left[0]-right[0])+abs(left[1]+right[1]), c.S//10**11)
