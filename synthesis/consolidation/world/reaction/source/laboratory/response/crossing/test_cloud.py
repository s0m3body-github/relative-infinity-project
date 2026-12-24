"""Experimental controls for the finite moving-cloud readout."""
import unittest
import numpy as np
from . import common as c, cloud as m


class Passage(unittest.TestCase):
    def test_inventory(self):
        self.assertEqual(len(c.RUNS),9)
        self.assertEqual(c.score(c.BASE)["miss"],[17,19,21])
        self.assertEqual(c.score(c.BASE)["lost"],[21])
        self.assertEqual(c.score(c.REFERENCE,True)["miss"],[17,19])
        self.assertAlmostEqual(c.score(c.BASE)["switch"][8],2.289407,places=5)
        self.assertAlmostEqual(c.score(c.REFERENCE,True)["switch"][8],1.468493,places=5)

    def test_mass(self):
        for z in (-1.6,-.12,0.,.04):
            f = m.source(7,18)
            xyz = np.array([[0.,0.,z],[0.,.003,z],[0.,-.003,z]])
            y = m.field(*xyz.T,f)
            self.assertAlmostEqual(y[0],c.p.sector_kernel(z),delta=1.e-9)
            self.assertAlmostEqual(y[1],y[2],places=11)

    def test_weights(self):
        f = m.detect(np.full((8,2,6,3),.015),np.ones((8,2),complex))
        np.testing.assert_allclose(f,0.,atol=1.e-12)
        response = np.zeros((8,2,6,3))
        response[:,0,:,1] = -.007
        np.testing.assert_allclose(m.detect(response,np.full((8,2),.55j))[:,1],-.091)

    def test_limit(self):
        f,_,_ = m.integrate("corrected","axis","cold",1,5,12,48,1)
        np.testing.assert_allclose(m.detect(f,np.ones((1,2))),c.BASE,atol=2.e-7)
        for k in ("incoming","fixed","coast"):
            f,_,_ = m.integrate(k,"axis","cold",1,5,12,48,1)
            np.testing.assert_allclose(m.detect(f,np.ones((1,2))),c.phases(k),atol=2.e-7)
