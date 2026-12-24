"""Restore rejected observations with one weighting rule, retaining signed controls."""
import unittest
import numpy as np
from . import link,sideband as sb


class Veto(unittest.TestCase):
    def test_pure_states(self):
        for h in (0,1):
            aligned = 1-2*h
            self.assertEqual(sb.parity([.5,0,0,.5],"XX",h),aligned)
            self.assertEqual(sb.parity([0,.5,.5,0],"ZZ",h),1.)
        self.assertAlmostEqual(sb.combine(.81,.17,90,100),.746)
        with self.assertRaises(ValueError):
            sb.combine(.81,.17,101,100)

    def test_measured(self):
        for k in link.LINKS:
            a = sb.calibration(k,"histogram")
            for key,part in a["parts"].items():
                self.assertGreater(part["events"],0)
                self.assertGreater(part["error"],0.)
                self.assertLessEqual(abs(part["axes"][2]),1.2)
            self.assertTrue(0<a["fidelity"]<.6)
            self.assertAlmostEqual(a["fidelity"],(1+sum(a["axes"]))/4)
            self.assertLess(sb.calibration(k,"after")["fidelity"],sb.calibration(k,"during")["fidelity"])
            self.assertAlmostEqual(sb.gain(k,"fidelity"),link.factor(
                link.optical(k,15.,True,1.,.90),link.target(k,15.,True)[0]))

    def test_fixed_receiver(self):
        d = sb.run("diffusion","count","fidelity","histogram","redistribute")
        s = d["signed"]["separate"]
        self.assertAlmostEqual(s["receiver"]["10/unconditional/X"],-.5119893803759082,places=9)
        self.assertAlmostEqual(s["links"]["AB/7.5/filtered"],3.086062317279406,places=8)
        self.assertAlmostEqual(s["links"]["AB/15/filtered"],0.,places=9)
        self.assertEqual(len(s["receiver"]),42)
        self.assertEqual(len(s["links"]),28)
        self.assertLessEqual(s["receiver"]["7.5/unconditional/X"],0.)
        self.assertGreater(d["screen"]["separate"]["tested"],500)
