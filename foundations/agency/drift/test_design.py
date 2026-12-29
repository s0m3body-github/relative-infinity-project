from fractions import Fraction as F
import unittest

from .design import compare
from ..actuator.meter import free


class Design(unittest.TestCase):
    def test_constant(self):
        for r in (7,8):
            ref = free(5,6,r)
            z = compare((8,8,6,r),1,5)[5]
            self.assertEqual(z["signed"],ref["signed"])
            self.assertEqual(z["live"],ref["available"])
            self.assertEqual(z["fixed"],ref["fixed"])
            self.assertEqual(z["late"],0)

    def test_strobe(self):
        z = compare((8,6,8,8),0,6)
        self.assertEqual(z[2]["signed"],F(1,2))
        self.assertEqual(z[3]["signed"],F(25,32))
        self.assertEqual(z[6]["signed"],F(463,512))
        self.assertEqual(z[6]["fixed"],F(863,1024))
        self.assertEqual(z[6]["late"],0)

    def test_alias(self):
        z = compare((7,6,6,7),0,4)
        self.assertEqual(z[2]["signed"],F(1,2))
        self.assertEqual(z[3]["signed"],(1+F(7,8)**3*F(6,8)**4)/2)
        # A first forecast demanded a different policy as early as three slots.
        self.assertEqual(z[3]["topic"],0)
        self.assertEqual(compare((7,4,6,7),0,4)[4]["topic"],F(1861461,268435456))
        self.assertEqual(compare((8,0,8,7),0,5)[5]["signed"],F(1,2))

    def test_change_only_stakes(self):
        from .tree import audit
        z,details = audit(7,6,8,8,1,4)
        self.assertEqual(z[4]["late"],F(7413,2097152))
        self.assertEqual(z[4],compare((7,6,8,8),1,4)[4])
        self.assertTrue(details[4]["sign"])
