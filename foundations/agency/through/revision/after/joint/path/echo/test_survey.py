import unittest
from . import survey as s
from .. import rounded as r


class Survey(unittest.TestCase):
    def test_isolation(self):
        for j,name in [(0,"plain"),(101,"match")]:
            for mode in r.NOISE:
                d=s.design(j)
                profile=s.point(d,s.limit(d,0.,0.),1.,mode)
                old=r.profile(name,5,.99,mode)
                self.assertEqual(profile["n"],old["n"])
                self.assertAlmostEqual(profile["score"],old["score"])

    def test_controls(self):
        for j in (0,25,50,100,101):
            d=s.design(j)
            bounds=[s.limit(d,x,x) for x in (0.,.1,.5,1.)]
            self.assertEqual(sorted(bounds),bounds)
            self.assertIsNone(s.point(d,bounds[-1],1.,"source")["n"])
            self.assertIsNone(s.point(d,bounds[0],0.,"source")["n"])

    def test_noise(self):
        d=s.design(50)
        self.assertEqual(sorted(s.point(d,1.3,1.,m)["score"] for m in r.NOISE),
                         [s.point(d,1.3,1.,m)["score"] for m in reversed(r.NOISE)])
