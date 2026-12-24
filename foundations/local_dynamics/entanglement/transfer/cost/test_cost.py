"""Run inside the scheduler. No change to the original transfer verdicts."""
import unittest
import numpy as np
from .. import frames, memory, receiver
from . import exposure as e, readout as r, duration as d, probe as p


class CostChecks(unittest.TestCase):
    def test_equivalent_exposures(self):
        from .batch import exposure_error
        a = dict(f=.3, held=[1000], prediction=[.7], inside=True)
        b = dict(a, prediction=[float(np.nextafter(.7,1.))])
        self.assertGreater(exposure_error(a,b)[0],0.)
        for different in (dict(a,prediction=[.7+1.e-10]), dict(a,held=[500]),
                          dict(a,inside=False), dict(a,extra=1), dict(a,prediction=[]),
                          dict(a,f=float("nan"))):
            with self.assertRaises(ArithmeticError):
                exposure_error(a,different)

    def test_equal_wait(self):
        for pulse in ("wP","woP"):
            for axes in ("XY","Z"):
                x, *_ = memory.series("wL",pulse,axes)
                t, *_ = memory.series("woL",pulse,axes)
                np.testing.assert_array_equal(x,t)
                for split in e.SPLITS:
                    self.assertFalse(e.train(x,split)[x==1000].any())
                    self.assertGreaterEqual(sum(e.train(x,split)),3)

    def test_cadence_and_sign(self):
        n = np.array([250., 1000., 5000., 8000.])
        for law in e.LAWS:
            np.testing.assert_allclose(e.loss(law,n,5000.,2.,0.),(n/5000)**2)
        a = e.loss("attempt",n,5000.,2.,.2)
        np.testing.assert_allclose(a,e.loss("duration",n,5000.,2.,.2))
        self.assertTrue(np.all(a > (n/5000)**2))
        self.assertTrue(np.all(e.loss("clock",n,5000.,2.,.2) < (n/5000)**2))
        np.testing.assert_allclose(e.loss("shuffle",n,5000.,2.,1.),n/5000)
        np.testing.assert_allclose(e.loss("shuffle",n,5000.,1.,.75),n/5000)
        np.testing.assert_allclose(e.loss("attempt",n,5000.,2.,.2,True),(n/5000)**2)

    def test_controlled_recovery(self):
        n = np.array([1.,250.,500.,750.,1000.])
        pars = np.array([[.9,5000.,2.]])
        for law in ("clock","attempt","shuffle","fast","isotropic"):
            y = .9*np.exp(-e.loss(law,n,5000.,2.,.5))
            fitted = e.strength(law,n,pars,y[None,:],np.ones(5)*.02,120)
            self.assertAlmostEqual(fitted[0],.5,places=10)

    def test_original_receiver_and_linearity(self):
        v = float(np.exp(-(np.arange(1,1000)/5300)**1.1).mean())
        for ab,bc in (frames.source(), (frames.pair(receiver.link("AB")),frames.pair(receiver.link("BC")))):
            expected,weight = frames.transfer(ab,bc,True,True)
            coeff = r.endpoints((ab,bc))
            np.testing.assert_allclose(r.response(coeff,v),expected,atol=1.e-12)
            for s in (-.6,0.,.42,1.):
                direct,_ = frames.transfer(ab,bc,True,True,survival=s)
                np.testing.assert_allclose(r.response(coeff,s),direct,atol=1.e-12)
            with self.assertRaises(ValueError):
                frames.transfer(ab,bc,True,True,survival=1.1)

    def test_source_controls(self):
        for fast in (True,False):
            records = d.read(fast)
            self.assertEqual(len(records),3)
            for n,y,u,rejected,err in records:
                self.assertEqual(n[0],1000)
                self.assertTrue(np.all(np.diff(n)>0) and np.all(u>0))
                self.assertTrue(np.all((rejected>=0)&(rejected<1)))
        self.assertEqual(d.weight("attempt"),1.)
        self.assertAlmostEqual(d.weight("elapsed"),.7)
        self.assertAlmostEqual(d.weight("phase"),.49)

    def test_complete_local_distribution(self):
        for mode in p.MODES:
            a = p.exact(mode,.5,.5,0.)
            self.assertAlmostEqual(a["tv"],0.)
            a = p.exact(mode,.5,.5,.2)
            self.assertAlmostEqual(a["spin"],0.)
            self.assertAlmostEqual(a["early"],0.)
            self.assertAlmostEqual(a["late"],0.)
            if mode=="balanced":
                self.assertAlmostEqual(a["tv"],0.)
            elif mode=="hidden":
                self.assertAlmostEqual(a["first_pair"],0.)
                self.assertAlmostEqual(a["second_pair"],0.)
                self.assertGreater(a["tv"],0.)
            elif mode=="return":
                self.assertAlmostEqual(a["first_pair"],-a["second_pair"])
                self.assertAlmostEqual(a["total_tv"],0.)
                self.assertGreater(a["tv"],0.)
        self.assertAlmostEqual(p.exact("return",.5,.5,.2)["first_pair"],.2)
