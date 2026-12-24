import unittest
import numpy as np


class CooldownTest(unittest.TestCase):
    def test_drive_units(self):
        from .cooldown import probe_mhz
        # 10 nV peak on a 50 ohm line means 1e-18 W, hence 2.0185 MHz.
        self.assertAlmostEqual(probe_mhz(10.,0),2.0185)
        self.assertAlmostEqual(probe_mhz(10.,1),.937)

    def test_population_and_weak_limit(self):
        from .cooldown import evolve
        from . import microwave as m
        for key in ("1a","1b"):
            g,h,_,_ = m.tones(m.RATES[key])
            t,x,y,_=m.field((g,h,0.,0.), .2,.0005,.8)
            arr=np.array([[g,h,.8,0.,g],[g,h,.8,9.,g]])
            out,p=evolve(arr,t,x,True)
            np.testing.assert_allclose(out[0],y,atol=2.e-10)
            self.assertTrue(np.all(p>=-1.e-10))
            self.assertLess(float(np.max(p)),1.)
            self.assertGreater(float(np.max(p[1])),1.e-5)

    def test_passive_pole(self):
        from .cooldown import phase_model
        from .microwave import response, tones
        f=np.linspace(-140,140,51)
        r=phase_model(f,[6.,14.,.3,0.,0.])
        ref=response(2*np.pi*(f-.3),tones((6.,14.,0.)))
        np.testing.assert_allclose(r,ref)

    def test_cooldown_order(self):
        from .scan_input import bias,spectra
        f,ns,r,sets=bias()
        self.assertEqual(len(f),36)
        self.assertEqual(len(r),23)
        self.assertEqual(sets[1].shape,(3,2,18))
        self.assertAlmostEqual(ns[-2],18,delta=.3)
        self.assertAlmostEqual(ns[24],-14,delta=.3)
        delta,phase,slopes=spectra()
        np.testing.assert_allclose(delta[0],delta[1],atol=.01)
        self.assertEqual(slopes.shape,(2,300))
