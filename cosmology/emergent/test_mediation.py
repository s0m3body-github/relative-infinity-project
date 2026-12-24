"""Separate coherent interference, source-free motion and a local intervention."""
import unittest
import numpy as np
from . import mediation as m,carrier as c


class Mediation(unittest.TestCase):
    def test_isolated_phase_symmetry(self):
        a,b = [m.pair(12,"separate",.85,0.,.5,24,i) for i in (0,3)]
        for s in (a,b):
            c.advance(s,24)
        self.assertLess(float(np.max(abs(a.phi-b.phi))),1.e-13)
        self.assertLess(float(np.max(abs(a.z[0]-b.z[0]))),1.e-13)
        self.assertLess(float(np.max(abs(a.z[1]*np.exp(3j*np.pi/4)-b.z[1]))),1.e-12)

    def test_coherent_control(self):
        a,b = [m.pair(12,"shared",.60,0.,0.,24,i) for i in (0,4)]
        self.assertGreater(float(c.charge(a)[0]-c.charge(b)[0]),1.e-4)
        self.assertEqual(c.charge(a)[1],0.)
        self.assertAlmostEqual(m.read(a)[0],12.,delta=.15)

    def test_activation_delay(self):
        result = m.delay(12,0.,24,"matter")
        self.assertIsNone(result["violation"])
        self.assertGreater(result["peak"],1.e-9)
        self.assertGreaterEqual(result["first"],result["front"])
