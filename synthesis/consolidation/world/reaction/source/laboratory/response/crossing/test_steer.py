import unittest
import numpy as np
from . import common as c, steer as s


class Steering(unittest.TestCase):
    def test_limit(self):
        for mode in ("nominal","fixed","coast"):
            g = s.flight(mode,0.,"mid",80)
            f = s.table(0.,0.,"fine")
            phase = s.measure(g,f,0.,np.array([[0.,0.]]))[0]
            old = "corrected" if mode=="nominal" else mode
            np.testing.assert_allclose(phase,c.phases(old),atol=1.e-7)

    def test_recoil(self):
        for m in s.STEER:
            _,_,x = s.coordinates(m,.002,np.array([0.,c.p.T,2*c.p.T]))
            np.testing.assert_allclose(x[:,0,[0,2]],x[:,1,[0,2]],atol=1.e-12)
            self.assertGreater(x[1,0,1],x[0,1,1])

    def test_positions(self):
        self.assertTrue(max(np.linalg.norm(x) for x in s.POINTS)<.00500001)
        self.assertAlmostEqual(s.baseline("brake",.001),.24+27*56*c.p.RECOIL*.001)

    def test_repeats(self):
        triple = np.stack((c.BASE,c.REFERENCE))
        for i in range(2):
            np.testing.assert_allclose(c.pulls(triple)[i],c.pulls(triple[i]))
            np.testing.assert_allclose(c.switched(triple)[i],c.switched(triple[i]))
        np.testing.assert_allclose(c.combined(c.YRAW),c.Y,atol=1.e-12)
