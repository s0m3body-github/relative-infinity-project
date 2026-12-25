"""Independent clock protocols with known static and expanding worldlines."""
import unittest
import numpy as np
from . import clock_forecast as q


class Clocks(unittest.TestCase):
    def test_constant(self):
        t = np.arange(0.,832.,.25)
        c = q.r.record(t,np.zeros_like(t),t)
        d = q.observed(c,c,144,1,96.)
        self.assertAlmostEqual(d["drift"],0.)
        self.assertEqual(d["pulse"],1.)
        self.assertEqual(d["redshift"],0.)
        self.assertEqual(d["duration"],96.)

    def test_homogeneous(self):
        t = np.arange(0.,832.,.25)
        tau = 384*np.sinh(t/384)
        c = q.r.record(t,0*t,tau)
        d = q.observed(c,c,144,1,96.)
        ref = q.reference(tau, .25)
        p = q.forecast(ref,144,96.,d)
        for k in ("pulse","duration","redshift","drift"):
            self.assertAlmostEqual(d[k],p[k],delta=1.e-7)
        H = lambda s: np.sinh(s/384)/384/np.cosh(s/384)**2
        self.assertAlmostEqual(p["analytic_drift"],(1+p["redshift"])*H(240)-H(144),delta=1.e-9)
        self.assertGreater(p["analytic_drift"],0.)

    def test_doppler(self):
        t = np.arange(0.,832.,.25)
        c = q.r.record(t,0*t,t)
        d = q.observed(c,q.r.record(t,12+.1*t,t),144,1,0.)
        self.assertAlmostEqual(d["redshift"],1/.9-1)
        p = q.forecast(q.reference(t,.25),144,12.,d)
        self.assertAlmostEqual(p["redshift"],0.)
        self.assertAlmostEqual(p["moving_redshift"],d["redshift"])

    def test_missing(self):
        t = np.arange(0.,100.,.25)
        c = q.r.record(t,t*0,t)
        with self.assertRaises(ArithmeticError):
            q.observed(c,c,144,1,96.)

    def test_donor(self):
        self.assertEqual(q.choose([0,1,2],0,1),2)
        self.assertIsNone(q.choose([0,1],1,0))
