"""Diagnostics of finite profiles, pulse parity and the recovered evidence."""
import unittest
import numpy as np
from . import record_audit as r


class Audit(unittest.TestCase):
    def test_derivative_and_uniform_background(self):
        x = np.arange(-48*24,48*24)/24
        for a in r.p.BASE:
            z = r.c.profile(x,a,.9,1.)
            np.testing.assert_allclose(r.sigma(x,a,.9),2*(z[0].conj()*z[1]).real,atol=1.e-13)
            self.assertAlmostEqual(r.response(x,a,.9).sum()/24,np.cos(a),delta=1.e-9)
        self.assertAlmostEqual(r.clock_rates(x,np.full_like(x,-.1),24)[0][0]/np.cos(.6),.9,places=12)

    def test_signed_centres(self):
        # Subtraction removes the static source moment contribution from a cosine drive.
        t = np.arange(0.,49.,8.)
        a,w = 2.,.02
        shift = -a*np.cos(w*t)
        second = np.diff(shift,n=2)/(np.cos(w*t[1:-1])*2*(1-np.cos(w*8))/w**2)
        np.testing.assert_allclose(second,a*w*w,atol=1.e-14)

    def test_subset_recovered_once(self):
        a,b = r.record("signal_comparison"),r.record("signal_left")
        self.assertEqual(len(a["rows"]),54)
        self.assertEqual(len(b["rows"]),9)
        for k,v in b["rows"].items():
            self.assertEqual(v,a["rows"][k])
        for k,v in b["inputs"].items():
            self.assertEqual(v,a["inputs"][k])

    def test_small_pulse_scaling(self):
        x = np.arange(2049)*1.e-7
        result = r.phase_change(x)
        self.assertAlmostEqual(result["last_rate"],1.e-7,places=15)
        self.assertAlmostEqual(result["mean_rate"],1.e-7,places=15)
