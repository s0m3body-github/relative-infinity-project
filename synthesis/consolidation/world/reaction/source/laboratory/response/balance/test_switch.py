"""The upper measurement must never leak into its own readout calibration."""
import unittest
import numpy as np
from . import switch as s


class Switch(unittest.TestCase):
    def test_affine(self):
        p = np.array([-.24,.16,-.19])
        for gain,bias in ((.8,.002),(1.2,-.004)):
            y = gain*p+bias*s.V
            e = np.array([.01,.04,.05])
            z = s.predict(p,y,e,"both")
            self.assertAlmostEqual(z["forecast"],y[1])
            self.assertAlmostEqual(z["gain"],gain)
            self.assertAlmostEqual(z["bias"],bias)
            y[1] += .9
            self.assertAlmostEqual(s.predict(p,y,e,"both")["forecast"],z["forecast"])

    def test_units(self):
        p = np.array([-.16,.19,-.12])
        for g,b,k in ((1.2,0.,"gain"),(1.,.017,"bias"),(1.,0.,"base")):
            y = g*p+b*s.V
            self.assertAlmostEqual(s.predict(p,y,np.ones(3),k)["forecast"],y[1])

    def test_cancel(self):
        v = np.array([[.2,.25,.35],[.2,.25,.35]+s.V*.1])
        y = np.array([[.2,.25,.35]]*2)
        e = np.full((2,3),.001)
        self.assertFalse(s.feasible(y,v,e,"fixed","fixed")["ok"])
        self.assertTrue(s.feasible(y,v,e,"fixed","run")["ok"])
        v[-1,1] += .05
        self.assertFalse(s.feasible(y,v,e,"fixed","run")["ok"])

    def test_original(self):
        self.assertEqual(len(s.RUNS),9)
        self.assertEqual(s.OLD["results"]["corrected"]["miss"],[17,19,21])
        self.assertEqual(s.OLD["results"]["corrected"]["mismatch"],[21])
