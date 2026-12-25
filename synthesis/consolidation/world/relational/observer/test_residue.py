import unittest

from . import residue as r


class IntegerRule(unittest.TestCase):
    def test_equalities(self):
        for i,n,p,q,s,want in ((317,90,7,125,5,1),(127,108,56,1011,993,1),(204,881,57,1024,41,0)):
            self.assertEqual((r.R[i].numerator,r.R[i].denominator),(p,q))
            self.assertEqual(n*p%q,s)
            self.assertEqual(r.hit(s,q),want)

    def test_cycle(self):
        for f in r.R:
            s = 0
            for _ in range(f.denominator):
                s = r.advance(s,f.numerator,f.denominator)
            self.assertEqual(s,0)

    def test_over(self):
        self.assertTrue(r.outside()["examples"])
