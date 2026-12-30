import unittest
from . import disk as d


class Disk(unittest.TestCase):
    def test_return(self):
        z=d.evaluate(.24,.25,1024)
        self.assertLess(z["product"],z["caps"])
        self.assertLess(z["source"],.98645)

    def test_bound(self):
        for u,v in (([0.,0.,0.],[0.,0.,0.]),([0.,1.,0.],[0.,-1.,0.]),
                    ([.2,.3,.1],[-.4,.1,.8]),([0.,0.,1.],[1.,0.,0.])):
            for sign in (-1,1):
                self.assertLessEqual(d.norm(u,v,sign),1.+1e-10)
        self.assertAlmostEqual(d.norm([0.,1.,0.],[0.,-1.,0.],1),0.)

    def test_monotone(self):
        a,b=[d.evaluate(.206,.5,n) for n in (256,2048)]
        self.assertAlmostEqual(a["caps"],b["caps"])
        self.assertLessEqual(b["product"],a["product"]+1e-10)
