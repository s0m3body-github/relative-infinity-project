"""Finite linewidth to the signed helium quenching asymmetry and detector ratios."""

import unittest
from math import pi

from quantum.electron_current.radiation import plaquette, quench


class QuenchReadout(unittest.TestCase):
    def test_zero_field_and_spin_reversal(self):
        tau = float(plaquette.dipole(2).at_spacing_ns.low)
        l, fs = 14042.51, 175593.54
        d, gamma = l-fs, 1000/(2*pi*tau)
        expected = 3*gamma*fs/(4*d*d-2*l*d+7*l*l+9*gamma**2/4)
        self.assertAlmostEqual(quench.stark(0, l, fs, tau).asymmetry, expected, places=14)
        a = quench.stark(492.2, l, fs, tau)
        self.assertEqual(quench.stark(492.2, l, fs, tau, spin=-1).asymmetry, -a.asymmetry)
        self.assertEqual(quench.stark(492.2, l, fs, tau, spin=0).asymmetry, 0)
        self.assertLess(a.asymmetry, expected)

    def test_finite_field_eigenvalue_and_field_reversal(self):
        tau = float(plaquette.dipole(2).at_spacing_ns.high)
        for field in (144, 246.71, 492.2, 532.2):
            s = quench.stark(field, 14042.51, 175593.54, tau)
            a, b = 14042.51+0.5j * (1000/(2*pi*tau)), 14042.51-175593.54+0.5j * (1000/(2*pi*tau))
            v = field*quench.MHZ_PER_VCM
            residual = s.shift-3*v*v/(a+s.shift)-6*v*v/(b+s.shift)
            self.assertLess(abs(residual), s.shift_error_mhz)
            self.assertLess(s.shift_error_mhz, 1e-8)
            self.assertEqual(quench.stark(-field, 14042.51, 175593.54, tau), s)
        self.assertAlmostEqual(quench.induced_rate(492.2, 14042.51, 175593.54, tau)/1e6, 15.31, delta=.04)

    def test_published_reversals_and_three_actual_intercepts(self):
        asym = quench.report()
        ratios = quench.report(ratios=True)
        for report in (asym, ratios):
            self.assertEqual((report["status"], report["standard"]["status"]), ("PASS", "PASS"))
            for p in report["comparison"]["points"]:
                for key in ("hajduch", "standard"):
                    a,b = p[key+"_bounds"]
                    self.assertLessEqual(a, p[key])
                    self.assertLessEqual(p[key], b)
                    self.assertLess(max(abs(v-p["observed"]) for v in (a,b)), 2*p["observed_se"])
        self.assertEqual([p["observed"] for p in asym["comparison"]["points"]], [.00769,.0076027])
        r1,r2,r3 = ratios["comparison"]["points"]
        self.assertEqual([p["observed"] for p in (r1,r2,r3)], [1.0153150,1.0152986,1.0153176])
        self.assertEqual(r1["hajduch"], r2["hajduch"])
        self.assertAlmostEqual((r3["hajduch"]-r1["hajduch"])*1e6, -3.6, delta=.15)
        self.assertGreater(r1["hajduch_bounds"][1]-r1["hajduch_bounds"][0], 6e-6)

    def test_optical_limit_on_an_unseen_additional_width(self):
        trial = quench.extra_width_control()
        lo, hi = trial["fraction_bracket"]
        self.assertEqual(trial["limiting_run"], "1992 run 2")
        self.assertGreater(lo, .0015)
        self.assertLess(hi, .0020)
        self.assertLess(hi-lo, 1e-10)
        for r in trial["runs"]:
            self.assertLessEqual(r["lower_ratio_at_lo"], r["observed"]+2*r["error"])
            self.assertGreater(r["lower_ratio_doubled"]-r["observed"], 600*r["error"])
        row = next(r for r in trial["runs"] if r["campaign"] == trial["limiting_run"])
        self.assertGreater(row["lower_ratio_at_hi"], row["observed"]+2*row["error"])
