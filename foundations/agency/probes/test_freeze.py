from fractions import Fraction as F
import unittest

from .freeze import center, cal, frozen, published, issue


class Freeze(unittest.TestCase):
    def test_record(self):
        for k in ("1200","1400"):
            w,b,c,r,s = center(k)
            original = published(k)
            active,opponent,_ = issue(k,(w,b,c,r,s))
            self.assertEqual(active,F(original["active"]["mean"]["intact"][0]))
            self.assertEqual(opponent,F(original["reference"]))
            self.assertGreater(active,opponent)

    def test_disconnected(self):
        w,b,c,r,s = center("1200")
        for arm in ("-","E","D","M"):
            self.assertTrue(all(x==y for x,y in cal(arm,b,F(0))[0]))
        x,y,_ = issue("1200",(w,b,c,F(0),F(0)))
        self.assertLessEqual(x,y)
