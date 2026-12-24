"""Executable checks fixed before the new comparisons."""
import unittest
import numpy as np


class Resolution(unittest.TestCase):
    def test_depth_receipts(self):
        from .reduce import check_exposure
        # 5 ms, blocks 0 and 2, same transverse input on D1 and Brain.
        a=dict(depth=36.12564161794997,phase=[0.,1.,2.],steps=109720)
        b=dict(a,depth=36.12564161794995)
        self.assertEqual(check_exposure([a,b],"rescaled",a["depth"]),[b["depth"],a["depth"]])
        for field in (dict(phase=[0.,1.,2.00001]),dict(steps=109760),dict(depth=36.125642),
                      dict(depth=float("nan"))):
            with self.assertRaises(ValueError):
                check_exposure([a,dict(b,**field)],"rescaled",a["depth"])
        with self.assertRaises(ValueError):
            check_exposure([a,b],"higher",a["depth"])
        with self.assertRaises(ValueError):
            check_exposure([a,b],"rescaled",30.)

    def test_map(self):
        from . import depth
        y,x = np.mgrid[0:401:7,0:403:9]
        u,v = (x-12)/197, (y-7)/197
        field = -20*np.cos(2*np.pi*v)**2-35*np.cos(np.pi*u)**2-30*np.cos(np.pi*(u+v))**2
        a = depth.coefficients(x.ravel(),y.ravel(),field.ravel()+23,197,197,1)
        np.testing.assert_allclose(a["depths"],[20,35,30],atol=1.e-9)
        self.assertLess(a["rms"],1.e-9)
        b = depth.coefficients(x.ravel(),y.ravel(),field.ravel(),197,197,-1)
        self.assertGreater(b["rms"],4.)

    def test_state(self):
        from . import paired
        u=np.zeros((4,2,2),complex)
        u[0,0,0]=1
        u[2,1,1]=1
        v=u*np.array([1j,-1j])
        np.testing.assert_allclose(paired.compare(u,v)["loss"],0,atol=1.e-13)
        np.testing.assert_allclose(paired.compare(u,v[:,:,::-1])["loss"],1)

    def test_clock(self):
        from . import paired
        from .. import dynamics as c
        g=c.grid(10,8,2,2,.75,.15,20.,30.)
        e,u,_=c.prepare(g,5,12)
        h=c.grid(10,8,2,2,.75,.15,20.,30.,offset=0.)
        args=(e[:2],u[:,:,:2],.18,[.5,1.])
        reports=[]
        for n in (800,1600):
            a=c.evolve(g,*args,"local",.30,locked=n,capture=True)
            b=c.evolve(g,*args,"wave",768,locked=6400,capture=True)
            z=c.evolve(h,e[:2]-g.offset,*args[1:],"local",.30,locked=n,capture=True)
            w=c.evolve(h,e[:2]-g.offset,*args[1:],"wave",768,locked=6400,capture=True)
            self.assertEqual(a["steps"],z["steps"])
            np.testing.assert_allclose(b["density"],w["density"],atol=2.e-10)
            reports.append((np.linalg.norm(a["density"]-b["density"]),
                            np.linalg.norm(a["density"]-z["density"])))
            self.assertEqual(a["states"].shape,(3,len(g.z),g.h,2))
        self.assertTrue(np.all(np.array(reports[1])<np.array(reports[0])))
        with self.assertRaises(ValueError):
            c.evolve(g,*args,"local",.30,locked=2)

    def test_readout(self):
        from . import imaging
        pixel=np.arange(-12,13)
        a=np.exp(-.5*((pixel[None,:]-np.array([[0.],[1.]]))/1.8)**2)
        q=imaging.fit(a,0.)
        self.assertAlmostEqual(q["image"][-1]*.228,1.,places=6)
        self.assertAlmostEqual(q["pixel"][-1]*.228,1.,places=5)
        self.assertAlmostEqual(q["skew"][-1],0.,places=5)
        a[1,3]+=.15
        t=imaging.fit(a,0.)
        self.assertGreater(t["image"][-1],t["pixel"][-1])
        self.assertLess(t["skew"][-1],0.)
