"""Freeze the local equation, geometry and instrument checks before computing forces."""
import unittest
import numpy as np
from . import field


class StaticField(unittest.TestCase):
    def test_operator(self):
        for kind in ("common","prior","axis"):
            z = field.verify(kind)
            self.assertLess(z["equation"],2.e-12)
            self.assertLess(z["opposite"],2.e-14)
            self.assertGreater(z["missing"],.01)

    def test_load(self):
        rng = np.random.default_rng(42)
        x = rng.normal(size=(14,3))*4
        w = rng.uniform(size=14)
        w /= w.sum()
        for order in (1,3,5):
            q,start = field.spread(x,w,order)
            self.assertGreaterEqual(q.min(),0)
            self.assertAlmostEqual(q.sum(),1.,places=12)
            mean = np.array([(q*p).sum() for p in np.indices(q.shape)])+start
            self.assertLess(np.max(abs(mean-w@x)),1.e-12)

    def test_reciprocity(self):
        f = field.kernel(32)
        a = np.array([[.2,-2.1,1.1],[0.,.3,.8]])
        b = a+np.array([9.11,4.7,-.92])
        w = np.array([.65,.35])
        for order in (1,3,5):
            v = field.response(f,a,w,b,0,order)
            reverse = field.response(f,b,w,a,0,order)
            self.assertAlmostEqual(float(w@v),-float(w@reverse),places=13)
            self.assertGreater(float(w@v),.004)

    def test_mass(self):
        from . import pendulum as m
        r = m.balance()
        self.assertLess(r["printed_kg"],250)
        self.assertGreater(r["radius_kg"],1300)
        self.assertTrue(.30<r["derived_m"]<.35)
        self.assertAlmostEqual(m.mass(r["derived_m"]),1498.,places=7)

    def test_survey(self):
        from . import rotor
        for t in (rotor.mirror(6),rotor.slug(6)):
            pts,w = t
            self.assertAlmostEqual(w.sum(),1.,places=13)
            self.assertLess(np.max(abs(w@pts)),1.e-12)
        self.assertEqual(rotor.symmetry(6,3),0)
        self.assertEqual(rotor.symmetry(4,2),0)
        self.assertEqual(rotor.symmetry(2,2),2)
