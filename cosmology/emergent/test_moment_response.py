"""Independent checks for the log-mass and source-moment predictions."""
import unittest
import numpy as np
from . import moment_response as r, frequency as old


class Moments(unittest.TestCase):
    def test_source_moment_against_profiles(self):
        for a in (.4,.6,.85,1.,r.MATCH,1.3):
            row = r.stationary(a)
            self.assertLess(abs(row["I2"]-row["integrated"]),2.e-10)
            self.assertLess(abs(row["K"]-row["integrated_K"]),2.e-10)
            self.assertLess(abs(row["total"]-4*np.sin(a)),1.e-10)

    def test_static_temporal_and_null(self):
        item = r.spectrum("base",192,112,.01)
        self.assertAlmostEqual(item["series"]["temporal2"],.4734310494,delta=2.e-9)
        self.assertAlmostEqual(item["series"]["spatial2"],-.4734310494,delta=2.e-9)
        self.assertLess(abs(item["null"]["delta"]),1.e-9)
        self.assertLess(abs(item["series"]["null4"]),1.e-9)
        self.assertLess(item["uniform"]["gauge"],1.e-9)

    def test_replay_unaltered_instrument(self):
        ref = old.solve("passive",384,112,.04,False)
        data = r.spectrum("base",384,112,.04)
        self.assertAlmostEqual(data["uniform"]["delta"],ref["difference"][0],delta=1.e-10)
        self.assertLess(data["static"]["offset_error"],1.e-8)

    def test_frozen_angle_and_dispersions(self):
        self.assertEqual(r.PAIRS["matched"][1],1.29877495384)
        self.assertLess(abs(r.K(r.MATCH)-r.K(.60)),1.e-9)
        w,k = r.on_shell(1.)
        self.assertAlmostEqual(w,k,places=14)
        w,k = r.on_shell(.5)
        self.assertGreater(w,k)
        w,k = r.on_shell(2.)
        self.assertLess(w,k)
