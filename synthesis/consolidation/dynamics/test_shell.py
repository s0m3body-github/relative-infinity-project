"""Predictions frozen before running the constrained moving-shell comparison."""
import unittest
from . import shell


class Shell(unittest.TestCase):
    def test_return_to_stationary_measurements(self):
        for gas in ("rep4","rep1","helium"):
            for star in shell.anchors(gas,"0"):
                bg = shell.background(gas,star)
                self.assertLess(bg["error"],2e-7)
                if gas=="helium":
                    self.assertTrue(25 < star["logg_z"] < 26)

    def test_fixed_count_work_and_kinetic_cost(self):
        for gas in ("rep4","rep1","helium"):
            bg = shell.background(gas,shell.anchors(gas,"0")[0])
            r = shell.perturb(bg,"tilt",.002)
            self.assertLess(r["first_error"],2e-4,r)
            self.assertLess(r["strain_error"],2e-4,r)
            self.assertLess(r["kinetic_error"],2e-4,r)

    def test_shared_response_and_counterexample(self):
        for gas in ("rep1","rep4","helium"):
            for star in shell.anchors(gas,"0"):
                bg = shell.background(gas,star)
                grid = shell.operators(bg,320,"uniform")
                s = shell.spectrum(grid,"boost")
                self.assertEqual(s["square"][0]>0,star["rising"])
                self.assertLess(max(s["diff"]),.002)
                self.assertLess(s["sound2"],1.)
                self.assertGreater(shell.spectrum(grid,"bare")["square"][1],s["square"][1])
                self.assertLess(shell.spectrum(grid,"extra")["square"][1],s["square"][1])

    def test_boost_scalar(self):
        for velocity in (-.81,.32):
            self.assertLess(abs(shell.frame(.37,.12,velocity,"boost")),1e-12)
            self.assertGreater(abs(shell.frame(.37,.12,velocity,"bare")),1e-4)
            self.assertGreater(abs(shell.frame(.37,.12,velocity,"extra")),1e-4)
