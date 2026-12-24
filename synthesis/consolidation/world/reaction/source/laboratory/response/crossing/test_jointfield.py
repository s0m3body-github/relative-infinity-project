import unittest
import numpy as np
from . import common as c, guardfield as g, jointfield as f


class JointField(unittest.TestCase):
    def test_exact_residual(self):
        u = np.array([-.31,.01,.76])
        m = g.tensor(np.array([.058,0.,0.]))
        coeffs,convert = f.conditions(m,False)
        x = convert@u
        a,q = g.axis()
        expected = c.pulls(c.BASE+(a@x+x@q@x).reshape(6,3)*c.SCALE)
        np.testing.assert_allclose(f.values(coeffs,u[None])[0],expected[c.PRIORITY],atol=1.e-10)
        self.assertAlmostEqual(float(np.linalg.norm(m@x)),float(np.linalg.norm(u)))

    def test_box(self):
        rng = np.random.default_rng(755)
        model,_ = f.conditions(g.tensor(np.array([.02451,.05257,.01])),True)
        x = np.array([.1,.2,-.13])
        r = np.array([.45,.31,.11])
        offsets = rng.uniform(-1,1,(200,3))*r
        middle,width = f.enclosure(model,x[None],r[None])
        self.assertTrue(np.all(abs(f.values(model,x+offsets)-middle)<=width+1.e-12))

    def test_disjoint(self):
        z = np.array([2.11,-2.11])
        a = np.array([[1.,0.,0.],[1.,0.,0.]])
        result = f.cover((z,a,np.zeros((2,3,3))),100)
        self.assertEqual(result["verdict"],"excluded")
        self.assertEqual(f.cover((.8*z,a,np.zeros((2,3,3))),100)["verdict"],"example")
