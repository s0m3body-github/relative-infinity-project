import unittest
import numpy as np
from . import receiver as r


class Receiver(unittest.TestCase):
    def test_preparation(self):
        for case in ("base","high","low","short","chirp","lag"):
            x,z,m,w=r.prepare(case,4,1,128,32)
            readings,taps,q=r.observe(x,z,m,w,128)
            self.assertLess(max(abs(v) for v in readings[:5]),1.e-11)
            self.assertGreater(min(taps),.1)
            self.assertAlmostEqual(q,4*r.CASES[case][0],11)
            if case not in ("chirp","lag"):
                i=len(x)//2
                rest=r.observe(x,z,np.ones_like(m),w,128)[0]
                np.testing.assert_allclose(rest[5:],1.,atol=2.e-8,rtol=0.)
                self.assertAlmostEqual(m[i],1.)

    def test_rhs(self):
        x,z,m,w=r.prepare("base",3,1,128,32)
        r.s.evolve(z,m,128,64,0,1/3)
        data,amp,q=r.observe(x,z,m,w,128)
        self.assertAlmostEqual(data[0],r.s.observe(z,x,128,1/3)[0],13)
        self.assertAlmostEqual(data[5],r.s.observe(z,x,128,1/3)[1],13)
        self.assertAlmostEqual(q,3.4,10)

    def test_reflection(self):
        a,b=[r.run("base_"+sign+"_a128") for sign in ("p","m")]
        u,v=np.asarray(a["samples"]),np.asarray(b["samples"])
        np.testing.assert_allclose(u[:,:,:5],-v[:,:,:5],atol=2.e-10,rtol=0.)
        np.testing.assert_allclose(u[:,:,5:],v[:,:,[5,7,6,8]],atol=2.e-9,rtol=0.)
