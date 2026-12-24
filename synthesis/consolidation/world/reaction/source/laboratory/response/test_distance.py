"""Radial perturbations must replay the original timed, extended-source outputs."""
import unittest
import numpy as np
from . import distance as d


class Distance(unittest.TestCase):
    def test_exact_annular_shells(self):
        for z in (0.,.045,.22):
            a = np.array([0.,.04,.070,.075,.08,.20,.40,1.0])
            r = d.cumulative(np.array([z]),np.array([1.]),a)
            i,j = np.hypot(z,d.p.INNER),np.hypot(z,d.p.OUTER)
            exact = np.zeros_like(a)
            for k,b in enumerate(a[1:],1):
                q = min(b,j)
                if q>i:
                    exact[k] = (2*(q-i)-(q*q-i*i)/b)/(j*j-i*i)
            np.testing.assert_allclose(r,exact,atol=2.e-11,rtol=0.)
            self.assertTrue(np.all(np.diff(r)>=-1.e-12))

    def test_preserve_discrepancies(self):
        base = d.tallies("corrected",5,1,"lo")
        drift = d.tallies("incoming",5,1,"lo")
        self.assertAlmostEqual(base["newton"],.355177,places=5)
        self.assertAlmostEqual(drift["newton"],.33671,places=5)
        self.assertLess(max(abs(v) for v in base["prefix"][:68]),1.e-12)
        self.assertGreater(abs(base["prefix"][-1]),.01)

    def test_minimum_cost(self):
        a = np.array([[.25,-.5],[1.,0.]])
        trial = d.solve(a,np.array([-.3,0.]),np.array([-.15,.05]),"free")
        self.assertAlmostEqual(trial["size"],.30)
        self.assertAlmostEqual(trial["shift"][0],-.15)
        self.assertFalse(d.solve(a,np.array([-.30,0.]),np.array([-.15,.05]),"soft")["ok"])

    def test_nonnegative(self):
        z = d.solve(np.array([[.25,.25]]),np.array([-.6]),np.array([-.55]),"free")
        self.assertFalse(z["ok"])
        self.assertTrue(d.solve(np.array([[.25,.25]]),np.array([-.6]),np.array([-.55]),"signed")["ok"])
