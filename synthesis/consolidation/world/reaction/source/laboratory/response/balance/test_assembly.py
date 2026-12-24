"""Cross-check body volumes, translation convention and the measured inertia."""
import unittest
import numpy as np
from . import assembly as a


class Assembly(unittest.TestCase):
    def test_solid(self):
        x,w = a.cylinder(4.,12.,10.,0.,0.,6)
        self.assertAlmostEqual(w.sum(),4*np.pi*6**2,places=9)
        self.assertAlmostEqual(w@x[:,2]/w.sum(),8.)
        self.assertAlmostEqual(w@(x[:,0]**2+x[:,1]**2)/w.sum(),18.)

    def test_assembly(self):
        pieces = a.parts("main",4)
        self.assertAlmostEqual(sum(w.sum() for x,w in pieces.values()),
                               .06338388+49.863e-6+1.821e-6+.003469612+.000773653+.0001584937)
        for i in range(2):
            q = a.measure(i,"main",4)
            self.assertLess(abs(q["inertia"]/a.tu.INERTIA-1),.001)
            self.assertLess(abs(q["relative_ppm"]),150)
            self.assertLess(max(abs(v) for v in q["first"]),1.e-15)
            self.assertAlmostEqual(sum(q["terms"][k]["inertia"] for k in q["terms"]),q["inertia"])
            self.assertLess(q["mixture_ratio"],.31)

    def test_tilt(self):
        for q in a.tu.TU:
            r = a.tu.rotation(q,.03)
            np.testing.assert_allclose(r@r.T,np.eye(3),atol=1.e-14)
            self.assertAlmostEqual(np.linalg.det(r),1.)
