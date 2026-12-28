from fractions import Fraction as F
import unittest

from . import carry as c


class Delivery(unittest.TestCase):
    def test_paid_continuity(self):
        z = c.front(5, 8, 14)
        self.assertEqual(z["own"], F(307, 512))
        self.assertEqual(z["own"]-z["wait"], F(53,8192))
        self.assertEqual(z["crossings"], [F(166,343)])
        self.assertGreater(z["own"], z["send0"])
        self.assertLess(z["own"], z["send1"])

    def test_lock(self):
        fixed = [c.follow(k,14) for k in (0,1)]
        self.assertEqual(fixed[0]["score"], F(1263,2048))
        self.assertNotEqual(fixed[0], fixed[1])
        for k in (0,1):
            row = c.follow(k,14,balance=True)
            self.assertEqual(row, c.pool(*fixed))
            self.assertEqual(row["score"], F(307,512))
            self.assertLess(row["miss_life"], F(7,8))
            self.assertGreater(row["miss_score"], c.follow(k,14,"wait",True)["miss_score"])
            self.assertGreater(row["score"], c.follow(k,14,"scramble",True)["score"])

    def test_orientation(self):
        for pair in ((5,8), (1,1), (8,8)):
            a,b = c.orient(*pair, 14)
            self.assertEqual(b[0], b[1])
            self.assertEqual(b[0], tuple((x+y)/2 for x,y in zip(*a)))
            if pair==(5,8):
                self.assertEqual(b[0][0], F(307,512))

    def test_unrelated(self):
        self.assertEqual(c.follow(0,0)["score"]*2, c.follow(0,0)["alive"])
        z = c.front(5,8,0)
        self.assertEqual(z["own"], z["life_score"])
        self.assertLessEqual(z["own"], z["send0"])
