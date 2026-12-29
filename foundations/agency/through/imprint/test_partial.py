from unittest import TestCase
from .partial import bound, access, adversary, tail


class Partial(TestCase):
    def test_complements(self):
        for r in range(2,15):
            self.assertLessEqual(bound(r+4,r,1),.5)
            self.assertLess(bound(r+4,r,2),1.)
            self.assertEqual(tail(r,-1),1.)
        self.assertAlmostEqual(bound(10,10,5),1.)

    def test_threshold(self):
        # With no visible sites the visible factor is an empty product.
        self.assertEqual(access(8,0,1)["sine"],2**-6)
        for n in (16,32,64):
            for r in range(n+1):
                self.assertEqual(access(n,r,n//8)["flags"],[])
        self.assertAlmostEqual(access(16,16,2)["sine"],.5516078009981271)

    def test_sector(self):
        row = adversary(5,2,1)
        self.assertGreater(row["cross"],.01)
        self.assertLess(row["error"],1e-12)
