from fractions import Fraction as F
import unittest

from .line import Route
from .flag import source, codes, decide, run


class Flag(unittest.TestCase):
    def test_equal_guess(self):
        path = Route(1,1,retention=F(1))
        data = source(path,F(1),0,0)
        self.assertEqual(data,source(path,F(1),1,1))
        a,b,c = [codes(data,k) for k in (1,2,3)]
        self.assertEqual([x["count"] for x in (a,b,c)],[1,8,27])
        self.assertEqual(a["guess"],F(1,2))
        self.assertEqual(b["guess"],c["guess"])
        self.assertEqual(c["guess"],F(15,16))
        self.assertEqual(b["live"],F(231,256))
        self.assertEqual(c["live"]-a["live"],2*(b["live"]-a["live"]))
        self.assertEqual(len(b["attain"]),4)

    def test_controller(self):
        path = Route(1,1,retention=F(63,64),s=F(63,64))
        for k in (1,2,3):
            readings = codes(source(path,F(1),0,0),k)
            for double in (False,True):
                p = decide(F(1,8),path,readings,double)
                for sign in (0,1):
                    score = run(p,F(1,8),path,F(1),sign,sign+5,double)
                    self.assertEqual(score["score"],p["score"])
                    self.assertEqual(score["paid"],p["paid"])
