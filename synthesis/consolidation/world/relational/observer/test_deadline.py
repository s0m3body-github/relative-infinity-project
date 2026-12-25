import math
import unittest
import numpy as np
from . import deadline as d


class Deadlines(unittest.TestCase):
    def test_equal_samples(self):
        for Q in d.SIZES:
            a = d.prepare(Q,"tie-low")
            b = d.prepare(Q,"tie-high")
            self.assertTrue(all(np.array_equal(x,y) for x,y in zip(a,b)))
            self.assertNotEqual(d.sample(Q,"low"),d.sample(Q,"high"))

    def test_common_geometry(self):
        for Q in d.SIZES:
            x,p,m,z,e = d.prepare(Q,"low")
            self.assertEqual(len(x),2*len(d.config(Q)[0])-1)
            np.testing.assert_allclose(x[1::2]-x[2::2]-10*p[2::2],1.)
            self.assertTrue(np.all(p[2::2]>.5))
            self.assertTrue(np.all(z[1::2,0]==1))

    def test_first_bank(self):
        t = d.table(128)
        self.assertEqual(t["thresholds"],4)
        self.assertEqual(t["flags"],[])
        self.assertLess(t["worst"],30.)
        self.assertGreater(t["analog_radius"],0.)

    def test_limit_solution(self):
        lam = math.pi*.82/2
        for t in (0.,2.,10.):
            r,u = d.critical(.82,t)
            self.assertAlmostEqual(math.tan(math.pi*r/4),math.exp(-lam*t))
            self.assertAlmostEqual(2*u-.82,-.82*math.sin(math.pi*r/2))
