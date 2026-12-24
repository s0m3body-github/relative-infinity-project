import unittest
import numpy as np


class BranchTest(unittest.TestCase):
    def test_isolated_and_competing_peaks(self):
        from .pulse_branches import fits
        t=np.linspace(-3,3,2001)
        single=np.exp(-.5*((t-.29)/.42)**2)+.04
        f=fits(t,single,.42,0)
        self.assertAlmostEqual(f["multi"],290.,places=3)
        self.assertLessEqual(f["error"],f["legacy_error"])
        double=sum(np.exp(-.5*((t-j)/.23)**2) for j in [-.9,.9])
        f=fits(t,double,.55,0)
        self.assertGreater(f["separation_ns"],1500.)
        self.assertLess(f["other_gap"],1e-6)

    def test_replay(self):
        from .pulse_branches import packet
        p=packet(1)
        self.assertAlmostEqual(p['scores']['linear']['clean']['legacy']['rms'],109.2728644,delta=.03)
        self.assertAlmostEqual(p['scores']['population']['clean']['legacy']['rms'],100.7232116,delta=.03)
        self.assertLess(p['refinement_nv'],.0001)
        self.assertEqual(len(p['scores']['population']['clean']['multi']['signed_ns']),41)
