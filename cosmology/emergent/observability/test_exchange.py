"""Use the actual energy derivative on both components."""
import unittest
import numpy as np
from . import exchange, weak


class Both(unittest.TestCase):
    def test_halves(self):
        x = np.arange(-128,128)/64
        a = np.exp(1j*np.pi*x)
        y = (np.array((a,.4*a)),np.array((.3*a,.7*a)),*(x*0 for _ in range(6)))
        for fd in (False,True):
            b = weak.Current(64,len(x),1,"both",.5,fd)
            c = weak.Current(64,len(x),1,"null",.5,fd)
            h = exchange.half(64,len(x),1,fd)
            for s,t,r in zip(b.rhs(y),c.rhs(y),h.rhs(y)):
                np.testing.assert_allclose((s+t)/2,r)
            self.assertAlmostEqual((b.totals(y)["H"]+c.totals(y)["H"])/2,h.totals(y)["H"])
