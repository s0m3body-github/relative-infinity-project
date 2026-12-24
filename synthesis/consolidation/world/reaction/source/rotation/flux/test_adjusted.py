"""The longer generator must still commute in the region used for the cut."""
import unittest
import numpy as np
from .adjusted import Extended
from .current import Meter


class Corrected(unittest.TestCase):
    def test_interior_and_component(self):
        n = 32
        u = np.random.default_rng(815).normal(size=(10,n,n,n))
        op = Extended(n,"skew","four")
        base = Meter(n,"skew","four")
        lu,g,s = op.fields(u)
        plain = base.fields(u)
        np.testing.assert_array_equal(lu,plain[0])
        np.testing.assert_array_equal(s,plain[2])
        inner = np.s_[:,10:-10,10:-10,10:-10]
        np.testing.assert_allclose(op.fields(lu)[1][inner]/n**2,base.fields(g)[0][inner]/n**2,
                                   rtol=0.,atol=1.e-10)
        self.assertGreater(np.max(abs(g[inner]-plain[1][inner])),.1)
        with self.assertRaises(ValueError):
            op.cut(8,1/n,u,u,u,plain,plain)
