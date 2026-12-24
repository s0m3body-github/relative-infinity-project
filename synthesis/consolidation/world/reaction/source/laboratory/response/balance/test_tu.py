"""Unit tests for signs, uniform spheres and rotation of the measured prism."""
import unittest
import numpy as np
from . import tu as t


class Balance(unittest.TestCase):
    def test_published(self):
        rows = t.periods()
        self.assertEqual([len(x["periods"]) for x in rows["series"]],[20,8,12,14])
        self.assertEqual([x["near_first"] for x in rows["series"]],[False,True,False,True])
        # Table VIII and Eq. 57 agree. Applying Eqs. 51, 52 and 56 to the
        # printed period columns instead gives distinct, reproducible values.
        for i,row in enumerate(rows["estimates"]):
            self.assertAlmostEqual(row["from_table"],t.TU[i]["G"],delta=.00001)
            self.assertAlmostEqual(row["contrast"],(1.682290534,1.672155715)[i],places=8)
            self.assertAlmostEqual(row["inferred"],(6.67370449,6.66956115)[i],places=7)
            self.assertGreater(abs(row["residual"]),.00004)
        self.assertLess(rows["estimates"][0]["empty"],0.)
        self.assertGreater(rows["estimates"][1]["empty"],0.)

    def test_interpolation(self):
        times = np.array([0.,2.,3.,5.,9.,10.])
        for start in (False,True):
            near = (np.arange(6)%2==int(not start))
            y = 11.+4*times+.75*near
            np.testing.assert_allclose(t.aba(y,times,near),.75,atol=1.e-13)

    def test_lens(self):
        d = np.array([.032,.04,.05,.1])
        b = np.array([0.,.01,.03,.044,.061,.10,.13,.16])
        R = .0285
        w = np.array([1.,-.7,-.6,.89])
        for derivative in (False,True):
            z = t.profile(d,w,R,b,derivative)
            exact = [w@t.lens(d,R,r)[int(derivative)] for r in b]
            np.testing.assert_allclose(z,exact,atol=1.e-10,rtol=0.)
        q,g = t.lens(d,R,.044)
        diff = (t.lens(d+1.e-8,R,.044)[0]-t.lens(d-1.e-8,R,.044)[0])/2.e-8
        np.testing.assert_allclose(g,diff,atol=1.e-7,rtol=1.e-7)
        self.assertTrue(np.all((q>=0)&(q<=1)))

    def test_uniform_block(self):
        b = np.array([0.,.054,.081,.114,.18])
        p = t.simulate(0,5,"bare",b)
        q = t.simulate(0,6,"volume",b)
        self.assertAlmostEqual(p[0]/q[0],1.,places=7)
        self.assertAlmostEqual(p[-1],0.,places=7)
        np.testing.assert_allclose(p/q[0],q/q[0],atol=.008)

    def test_finite_source(self):
        b = np.array([0.,.002,.003,.180])
        for i in (0,1):
            p = t.simulate(i,5,"full",b)
            np.testing.assert_allclose(p[:3],p[0],rtol=1.e-9)
            self.assertAlmostEqual(p[-1],0.,places=7)
            self.assertLess(abs(p[0]/t.TU[i]["coefficient"]-1),.002)
