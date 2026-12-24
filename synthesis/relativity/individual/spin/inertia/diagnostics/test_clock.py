import unittest

import numpy as np
from scipy.integrate import quad
from scipy.special import gammainc
from . import clock as d


class Clock(unittest.TestCase):
    def test_force(self):
        for kind in ("flat","mw"):
            np.testing.assert_allclose(d.force(np.array([8.,0.,0.]),kind),
                                       [-d.A0,0.,0.],rtol=1.e-12)
            self.assertEqual(d.galactic(0.,kind),0.)
        self.assertGreater(d.N[0],0.)
        self.assertGreater(d.shklovskii(1.,1.,0.),0.)
        self.assertEqual(d.shklovskii(2.,0.,0.),0.)
        self.assertAlmostEqual(d.shklovskii(2.,0.,3.),18*d.shklovskii(1.,1.,0.))
        def mass(r):
            return quad(lambda x:x**.2*np.exp(-(x/1.9)**2),0,r)[0]
        self.assertAlmostEqual(mass(10)/mass(8),
                        gammainc(.6,(10/1.9)**2)/gammainc(.6,(8/1.9)**2),places=10)

    def test_timing_and_predictions(self):
        for source in d.TIMES:
            X,_=d.design(source,"decay")
            beta=np.array([-17.,520.,310.])
            for day in np.unique(d.s.DAY):
                z=d.predict(X@beta,d.s.ERR,X,day,None)
                self.assertLess(z["chi2"],1.e-14)
                y=d.predict(X@beta,d.s.ERR,X,day,np.linalg.norm(beta[1:]))
                self.assertLess(y["chi2"],1.e-9)
        self.assertEqual(len(d.MOTION),2)
        for row in d.MOTION:
            self.assertEqual(row["source_id"],d.CAT["Gaia"].strip())
