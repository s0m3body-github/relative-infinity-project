import unittest

import numpy as np


class Thesis(unittest.TestCase):
    def test_scales_and_source_alignment(self):
        from . import protocol as p
        records = p.curves()
        self.assertEqual(len(records["measured"]["p"]), 13)
        self.assertLess(max(abs(r) for r in records["measured"]["signed"]), .00025)
        self.assertTrue(.09 < p.RAMSEY < .11)
        self.assertGreater(records["inhomogeneous"]["p"][7], records["inhomogeneous"]["p"][5])
        self.assertGreater(records["fit"]["p"][6], .43)

    def test_excitation(self):
        from . import protocol as p
        op, w, err = p.v.modes(.18, 32)
        report = p.transitions(op,w)
        self.assertAlmostEqual(report["ground_any"], -np.expm1(-.18**2))
        self.assertAlmostEqual(report["ground_one"], .18**2*np.exp(-.18**2))
        self.assertAlmostEqual(report["up"]+report["down"], err)
        self.assertAlmostEqual(report["up"]+report["down"], report["thermal_change"])

    def test_preserve_old_pulse(self):
        from . import protocol as p
        z = p.pulses()
        self.assertAlmostEqual(z["archived"]["short"]["p"][6], .45081038931, places=9)
        self.assertEqual(z["archived"]["counts"], [21,0,1,21,1,0])
        self.assertAlmostEqual(z["archived"]["long"]["p"][6], .50843233, places=7)
