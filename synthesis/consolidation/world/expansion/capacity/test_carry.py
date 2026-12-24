"""Initial-value transport, with no exact profile supplied after launch."""
import unittest
import numpy as np
from . import carry as c


class Carry(unittest.TestCase):
    def test_quarter_cell_shift(self):
        # A constant source cell contributes to the right part of its old
        # cell and the left part of its neighbour before limiting.
        u = np.zeros((1,5))
        u[0,2] = 1.
        m,p,edge = c.scatter(u,0*u,1.,np.full_like(u,.25))
        np.testing.assert_allclose(m, [[0,0,.75,.25,0]])
        np.testing.assert_allclose(p, [[0,0,.09375,-.09375,0]])
        self.assertEqual(edge,0.)
        q = c.limit(m,p)
        self.assertLessEqual(np.max(6*abs(q)-m),1.e-15)
        self.assertLess(q[0,3],0.)

    def test_affine_first_moment(self):
        u = np.zeros((1,5))
        u[0,2] = 1.
        m,p,edge = c.scatter(u,.1*u,.91,np.full_like(u,-.28))
        self.assertAlmostEqual(m.sum(), 1.)
        self.assertAlmostEqual(float(np.sum(m*(np.arange(5)-2)+p)), -.28+.091)
        self.assertEqual(edge,0.)

    def test_quiet_and_moving_frames(self):
        for motion,mesh in (("00",0),("11",1)):
            for step in (1,2):
                run = c.experiment(motion,.5,"axis",4,1.25,mesh,16,1,1,step)
                self.assertEqual(run["steps"],0)
                self.assertLess(run["return_mass"],1.e-14)
                self.assertAlmostEqual(run["start"][mesh],run["end"][mesh])
        for order in (0,1):
            run = c.experiment("10",.5,"axis",4,1.25,0,16,0,order,1)
            self.assertLess(run["mass"],1.e-12)
            self.assertGreater(run["steps"],0)
            self.assertLess(run["end"][0],run["start"][0])
            self.assertGreater(run["end"][1],run["start"][1])
            self.assertGreater(run["return_mass"],1.e-8)
            self.assertLess(run["travel"],.75)
