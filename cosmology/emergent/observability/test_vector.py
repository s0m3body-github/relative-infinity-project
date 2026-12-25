import unittest
import numpy as np
from . import vector as m


class HiddenState(unittest.TestCase):
    def test_observer(self):
        for j in range(9):
            c = m.mix(j/8)
            self.assertAlmostEqual(abs(c[1])**2,j/8,14)
            self.assertAlmostEqual(float(np.vdot(c,c).real),1.,14)
            self.assertAlmostEqual(abs(c.sum()-1),0.,14)
            self.assertAlmostEqual(abs(c[0]-c[1]),1.,14)

    def test_fixed_law(self):
        z = np.array([[[1j],[2]], [[-1],[1j]]])
        rhs = m.rhs(z,np.zeros(1),np.ones(1),1/3)
        np.testing.assert_allclose(1j*rhs[0,:,0], z[1,:,0]-np.array([2,3])*z[0,:,0])
        np.testing.assert_allclose(1j*rhs[1,:,0], z[0,:,0]-np.array([5,4])*z[1,:,0])

    def test_occupation(self):
        left = m.run(4,.04,32,32,4)
        right = m.run(9,.04,32,32,4)
        np.testing.assert_allclose(left["X"],right["X"],atol=1.e-11,rtol=0.)
        self.assertAlmostEqual(left["initial"],1.)
        self.assertLess(left["charge_error"],1e-8)

    def test_equal_response_if_interaction_removed(self):
        for name in ("X","y"):
            p = m.run(10,.04,32,32,4)
            q = m.run(0,.04,32,32,4)
            np.testing.assert_allclose(p[name],q[name],atol=1.e-9,rtol=0.)

    def test_onset_sign(self):
        left = m.run(4,.04,32,32,4)
        zero = m.run(0,.04,32,32,4)
        right = m.run(8,.04,32,32,4)
        d = (left["X"][8]-zero["X"][8])/(right["X"][8]-zero["X"][8])
        self.assertAlmostEqual(d,.25,delta=.03)
