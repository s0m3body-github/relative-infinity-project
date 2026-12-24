"""Directional freedom starts only at degree three."""
import unittest
import numpy as np
from . import extended as e, survey


class Extended(unittest.TestCase):
    def test_subspace(self):
        for degree in (3,4):
            task = e.Design(degree,False)
            v = np.zeros(task.dim)
            v[:3] = [.81,.2,-.25]
            orig = survey.bonds(survey.rule(.081,.002,-.005))
            vals = task.bonds(v)
            for k,x in zip(survey.KEYS,orig):
                self.assertAlmostEqual(vals[task.keys.index(tuple(k))],x,places=12)
            self.assertAlmostEqual(task.angular(v),survey.angular(survey.rule(.081,.002,-.005)),
                                   places=12)

    def test_analytic_jacobian(self):
        for full in (True,False):
            task = e.Design(3,full)
            z = task.initial(9)
            x = np.r_[z,0.]
            fun,jac = task.inequalities(2)
            v = np.random.default_rng(16).normal(size=len(x))
            h = 1.e-6
            ref = (fun(x+h*v)-fun(x-h*v))/(2*h)
            np.testing.assert_allclose(jac(x)@v,ref,rtol=1.e-5,atol=2.e-7)

    def test_angular_moments(self):
        model = e.Design(4,True)
        v = model.initial(18)
        r = model.bonds(v)
        x,y,z = np.array(model.keys).T
        w = (x*x+y*y+z*z)*model.mult*r/6
        self.assertAlmostEqual(w.sum(),1.,places=9)
        self.assertAlmostEqual(w@(x*x+y*y+z*z),4*v[0],places=8)
        m = model.mult*r
        # The sixth-order spatial coefficients must have the isotropic ratios.
        self.assertAlmostEqual(m@((x**6+y**6+z**6)/3-15*x*x*y*y*z*z),0.,places=7)
