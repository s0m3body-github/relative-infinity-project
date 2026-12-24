"""Prediction and adverse controls fixed before implementing feedback."""
import unittest
import numpy as np
from . import release as r


class Release(unittest.TestCase):
    def test_quadrupole_limit(self):
        for sector in r.SECTORS:
            self.assertAlmostEqual(r.factor(sector,0),1.,places=12)
            self.assertTrue(0<r.factor(sector,16)<r.factor(sector,32)<1)

    def test_cutoff(self):
        for sector in r.SECTORS:
            p = r.bath(64,0,sector)
            self.assertLess(float(np.min(p[1])),1.e-10)
            self.assertTrue(np.all(p[1]>=0))
            self.assertEqual(r.evolve(p,64,2,1.e5)["status"],"inertia")
            self.assertEqual(r.evolve(p,64,1,2.e7)["status"],"field")
            self.assertEqual(r.evolve(p,64,2,float(p[1].sum())*1.001)["status"],"step")
            self.assertGreater(float(p[1].sum()),float(r.bath(64,16,sector)[1].sum()))

    def test_two_updates(self):
        for sector in r.SECTORS:
            for n,width in ((16,0),(32,16)):
                z = r.compare(n,width,sector)
                self.assertLess(z["trajectory"],1.e-10)
                self.assertLess(z["drift"],1.e-10)
                self.assertGreater(z["open_drift"],1.e-6)
                self.assertGreater(z["feedback"],1.e-7)

    def test_kernel(self):
        for sector in r.SECTORS:
            self.assertLess(r.kernel_error(sector),1.e-12)
