"""Invariant, reversal and broken-link controls before scoring any measured shifts."""
import unittest
import numpy as np


class Drift(unittest.TestCase):
    def test_same_spectra_opposite_transport(self):
        from . import pump as p
        for a,b in (("forward","backward"),("pass20","turn20"),("pass30","turn30")):
            phi=np.arange(128)/128
            A=p.matrices(a,phi,16,.47,1)
            B=p.matrices(b,phi,16,.47,1)
            np.testing.assert_allclose(np.linalg.eigvalsh(A),np.linalg.eigvalsh(B),atol=2e-11)
            for tag in (a,b):
                np.testing.assert_allclose(p.matrices(tag,np.array([0.,1.]),16,.47,1)[0],
                                           p.matrices(tag,np.array([0.,1.]),16,.47,1)[1],atol=2e-12)

    def test_adiabatic_sign_and_links(self):
        from . import pump as p
        for tag,d in (("forward",1),("sliding",1),("backward",-1),
                      ("pass20",1),("turn20",0),("pass30",1),("turn30",0)):
            self.assertAlmostEqual(p.winding(tag,16,12,128,1)["drift"],d,places=7)
        self.assertAlmostEqual(p.winding("forward",16,12,128,0)["drift"],0.,places=7)

    def test_direct_transfer(self):
        from . import pump as p
        kwargs=dict(n=12,nk=4,steps=128,period=1.,cycles=2)
        a=p.propagate("forward",**kwargs)
        b=p.propagate("backward",**kwargs)
        self.assertLess(a["norm_error"],1.e-10)
        np.testing.assert_allclose(a["position"],-np.array(b["position"]),atol=1.e-8)
        self.assertGreater(abs(a["position"][0]),.02)
        fixed=p.propagate("fixed",**kwargs)
        np.testing.assert_allclose(fixed["position"],0.,atol=1.e-9)
        cut=p.propagate("forward",**kwargs,link=0.)
        np.testing.assert_allclose(cut["crossing"],0.,atol=1.e-12)

    def test_continuous_midpoint_current(self):
        from . import pump as p
        x=dict(n=12,nk=4,steps=256,period=50.,cycles=2,method="cayley")
        for path,sign in (("forward",1),("backward",-1),("fixed",0)):
            trial=p.propagate(path,**x)
            self.assertLess(trial["norm_error"],1.e-10)
            self.assertLess(trial["continuity"],1.e-10)
            self.assertAlmostEqual(trial["position"][0],sign,delta=.1)
        with self.assertRaises(ValueError):
            p.propagate("forward",12,4,256,50.,2,method="missing")
