import unittest
import numpy as np
from . import spectroscopy as d


class Spectroscopy(unittest.TestCase):
    def test_counts_units_and_catalogue(self):
        self.assertEqual(len(d.T),78)
        self.assertEqual(np.unique(d.DAY,return_counts=True)[1].tolist(),[24,29,25])
        self.assertEqual(d.ELM["ID"],"J0651+2844")
        self.assertEqual(int(d.ELM["Nobs"]),78)
        self.assertEqual(float(d.ELM["K"]),617.9)
        self.assertEqual(float(d.ELM["e_K"]),5.0)
        self.assertGreater(abs(d.PERIODS["catalogue"]-d.PERIODS["photo"]),0.1)
        self.assertLess(abs(d.PERIODS["early"]-d.PERIODS["photo"]),0.01)

    def test_zero_offset_and_phase(self):
        p=d.PERIODS["photo"]
        factor=np.sinc(90/p)
        for key in d.MODELS:
            nightly=d.DAY-d.DAY[0]
            y=73.+(nightly%13 if key in ("zeros","both") else 0)
            phase=2*np.pi*(d.T-d.T[0])*86400/p+2.17
            if key in ("phases","both"):
                phase+=.05*(nightly%7)
            v=y+628.2*factor*np.sin(phase)
            result=d.fit(d.T,v,d.ERR,d.DAY,p,key)
            self.assertAlmostEqual(result["amplitude"],628.2,places=6)
            self.assertLess(result["chi2"],1.e-12)
            shift=d.fit(d.T+0.125,v+1000,d.ERR,d.DAY,p,key)
            self.assertAlmostEqual(shift["amplitude"],628.2,places=6)
            self.assertLess(result["uncorrected"],620.)
            self.assertGreater(result["twice"],640.)

    def test_archived_and_fixed(self):
        for label,seconds in d.DURATIONS.items():
            ref=d.ARCHIVE[label]["fit"]
            t,v,sd=d.read("2012" if label=="later_90s" else "2011")
            out=d.fit(t,v,sd,t.astype(int),d.PERIODS["early"],"both",seconds)
            self.assertAlmostEqual(out["amplitude"],ref["amplitude"],delta=.0005)
            self.assertAlmostEqual(out["chi2"],ref["chi2"],delta=.0001)
        p=d.PERIODS["photo"]
        m=d.fit(d.T,d.V,d.ERR,d.DAY,p,"common")
        self.assertAlmostEqual(d.fixed(d.ERR,m["amplitude"]),m["chi2"],places=7)

    def test_calibration_change(self):
        gates=d.gates()
        self.assertTrue(gates["adopted"]["excluded"]["128/free/rounded"])
        self.assertTrue(gates["catalogue"]["excluded"]["128/profile/printed"])
        self.assertFalse(gates["slides"]["excluded"]["128/profile/printed"])
        self.assertTrue(all(g["contains_gr"] for g in gates.values()))

    def test_failed_shared_phase_subsets(self):
        for clock,weight in sorted(d.REPAIR):
            trial=d.runfit("zeros",clock,weight)
            self.assertLess(trial["max_linear_difference"],1.e-5)
            self.assertGreater(trial["old_max_difference"],1.e-5)
            if clock=="photo":
                self.assertEqual(len(trial["deleted_rows"]),78)
