"""Tests for conditional and eclipse-blind fits before evaluating a new geometry."""
import unittest
from unittest.mock import patch
import numpy as np
from . import refit as d


class Refit(unittest.TestCase):
    def test_blind_does_not_read_decay(self):
        th=np.array([.22,.08,85.,.04,.05,30.,29.,31.,.5,616.9])
        with patch.object(d.r,"magnitude",side_effect=AssertionError("clock leakage")):
            for timing in d.SHIFTS:
                e,k=d.convert(np.r_[th,332.], "blind",timing)
                self.assertEqual(k,332.)
                self.assertEqual(e[9],616.9)
                self.assertAlmostEqual(e[8],.5 if timing=="fitted" else d.r.delay(616.9,332.))

    def test_projection_and_velocity_trade(self):
        for rec in d.s.RECORDS:
            if rec["fold"]!="all" or not rec["name"].startswith("nominal/"):
                continue
            x=np.r_[rec["theta"],330.]
            for law in d.r.o.LAWS:
                th,k=d.convert(x,law,"circular")
                self.assertAlmostEqual(d.r.magnitude(th,k,law),9.09,places=9)
                self.assertAlmostEqual(th[9]/k,616.9/330.,places=12)
                self.assertEqual(th[8],d.r.delay(th[9],k))
                self.assertTrue(220<k<500)

    def test_training_partition(self):
        g=d.r.fits.model()
        rec=next(v for v in d.s.RECORDS if v["name"]=="nominal/5/roche" and v["fold"]==0)
        data,held,params,_=d.r.instrument(g,rec)
        self.assertEqual(int(held.sum()),157)
        self.assertEqual(int(data.use.sum()),533)
        x=np.r_[rec["theta"],rec["k2"]]
        for law in d.LAWS:
            a=d.objective(x,data,params,law,"circular","spectra")
            data.y[held]+=.003
            b=d.objective(x,data,params,law,"circular","spectra")
            np.testing.assert_array_equal(a,b)
