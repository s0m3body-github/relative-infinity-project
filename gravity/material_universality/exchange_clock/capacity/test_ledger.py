import unittest

import numpy as np
from . import ledger as m, clockfall as f


class PhaseChecks(unittest.TestCase):
    def test_roundtrip(self):
        for kind in ("coin","scalar"):
            trace = m.trace(64,.15,1/64,"phase",24,.31,kind,reverse=True)
            self.assertLess(trace["analytic"],1.e-10)
            z = trace["values"]
            self.assertLess(z["wraps"][0],1)
            self.assertAlmostEqual(z["lift"][0],1.,places=10)
            self.assertGreater(z["fall"][0],0.)
            self.assertLess(z["motion"][0],1.)
            self.assertEqual(z["wraps"][-1],0.)
            self.assertAlmostEqual(z["lift"][-1],1.,delta=2.e-8)
            self.assertLess(trace["gauge"],1.e-11)
        with self.assertRaises(ValueError):
            m.reduce([],m.CONFIG)

    def test_prior(self):
        z = m.trace(128,.15,2.**-18,"phase",24,.37,"coin")["values"]
        old = f.trace(128,.15,2.**-18,"phase",24,.37)["records"]
        for name in ("rest","motion","fall","first","lift"):
            np.testing.assert_allclose(z[name][:2],[old[name][0],old[name][-1]],atol=2.e-7)
        self.assertAlmostEqual(z["lift"][-1],1.,delta=.00001)
