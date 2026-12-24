"""Cross-check the launch normalization and the meaning of an odd pulse reading."""
import unittest
import numpy as np
from . import path_review as r


class Review(unittest.TestCase):
    def test_isolated_single_carrier(self):
        for v in (.25,-.375):
            a,x,_,_ = r.launch_rates(128,"passive",v,48)
            np.testing.assert_allclose(a,x,rtol=0.,atol=2.e-9)

    def test_other_field_changes_the_rate(self):
        a,x,b,rate = r.launch_rates(384,"inferred",.375,96)
        np.testing.assert_allclose(a,x,rtol=0.,atol=2.e-10)
        self.assertTrue(np.all(b<0.))
        self.assertGreater(np.max(abs(a-rate)),1.e-5)
        self.assertGreater(np.max(abs(b)),1.e-5)

    def test_equal_rate(self):
        r0,_,_,_ = r.launch_rates(128,"equal",.25,24)
        self.assertAlmostEqual(r0[0],r0[1],places=11)
        self.assertAlmostEqual(r.elapsed([120.,120.],r0),0.)

    def test_pulse_units(self):
        y = r.pulse("384_inferred_128_0.001",96)
        x = r.archive()["recovery"]["384_inferred_128_0.001"]["96"]
        self.assertAlmostEqual(y["end"],.001*x["phase"],places=14)
        self.assertAlmostEqual(y["peak"],.001*x["during"],places=14)
        self.assertAlmostEqual(y["last"],.001*x["last"],places=14)
