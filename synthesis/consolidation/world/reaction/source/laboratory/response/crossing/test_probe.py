import unittest
import numpy as np
from . import probe as p, bias as b


class Probe(unittest.TestCase):
    def test_reference(self):
        for (x,z),m in zip(((.058,0),(.088,0),(.073,.025),(.073,-.025)),b.probes("fine")):
            np.testing.assert_allclose(p.instrument(np.array([x,0.,z]),"fine"),m,
                                       atol=.01,rtol=1.e-6)

    def test_operator(self):
        rng = np.random.default_rng(515)
        m = p.instrument(np.array([.058,0.,.005]),"fine")
        a,q,h = p.response("base","fine")
        cap = p.bound(m,a,q,h)
        for _ in range(100):
            x = rng.normal(size=3)
            x /= np.linalg.norm(m@x)
            z = x@q@x
            self.assertLessEqual(b.UNIT*abs(82*a[2]@x+z),cap["vertical"])
            self.assertLessEqual(b.UNIT*(82*np.linalg.norm(a@x)+abs(z)),cap["free"])
            self.assertLessEqual(b.UNIT*abs(82*a[2]@x-.82*h@x+z),cap["gradient"])

    def test_no_bias(self):
        z = np.zeros((3,3))
        self.assertAlmostEqual(p.bound(np.eye(3),z,-2*np.eye(3),z[0])["free"],2*b.UNIT)
