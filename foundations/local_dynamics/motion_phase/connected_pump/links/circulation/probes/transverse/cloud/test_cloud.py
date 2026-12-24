"""Independent checks for the finite cloud, the propagators and the exposure clock."""
import unittest
import numpy as np
from scipy import fft


class Finite(unittest.TestCase):
    def test_wall_and_drive(self):
        from . import dynamics as c
        g=c.grid(10,8,2,2,.8,.15,20.,30.)
        y=np.random.default_rng(42).standard_normal((2,len(g.z),g.h,2))
        u=y[0]+1j*y[1]
        f=.127
        H=c.operator(g,f)
        real=fft.ifft(u,axis=1,norm="ortho")
        kinetic=fft.idst(fft.dst(u,type=1,norm="ortho",axis=0)*g.kin[:,:,None],type=1,axis=0,norm="ortho")
        ref=kinetic+fft.fft(real*c.potential(g,f)[:,:,None],axis=1,norm="ortho")
        np.testing.assert_allclose((H@u.reshape(-1,2)).reshape(u.shape),ref,atol=2.e-10)
        a=np.zeros_like(u)
        c.segment(g,a,u.copy(),.001,np.array([f]))
        np.testing.assert_allclose(a,-.002j*ref,atol=1.e-11)

    def test_matched_and_preserved(self):
        from . import dynamics as c
        g=c.grid(10,8,2,2,.75,.15,20.,30.)
        e,u,meta=c.prepare(g,10,16)
        self.assertLess(meta["residual"],2.e-7)
        self.assertTrue(np.all(np.diff(e)>=0))
        opts=dict(e=e[:2],u=u[:,:,:2].copy(),duration=.18,ends=[.5,1.])
        a=c.evolve(g,law="local",rate=.14,**opts)
        b=c.evolve(g,law="wave",rate=2048,**opts)
        aa=c.evolve(g,law="local",rate=.035,**opts)
        dist=lambda r:np.linalg.norm(r["density"]-b["density"])
        self.assertLess(dist(aa),dist(a))
        for q in (a,aa,b):
            self.assertLess(q["error"],1.e-8)
            self.assertEqual(q["density"].shape,(3,len(g.z),2))

    def test_static_and_reflection(self):
        from . import dynamics as c
        g=c.grid(10,8,2,2,0.,.15,20.,0.)
        e,u,_=c.prepare(g,4,12)
        for method,r in (("wave",2048),("local",.2)):
            out=c.evolve(g,e[:2],u[:,:,:2],.2,[1.],method,r)
            self.assertLess(np.linalg.norm(out["density"][1]-out["density"][0]),
                            .0005 if method=="wave" else 1.e-9)
