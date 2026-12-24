"""Ordinary launch controls for a passing null wave."""
import unittest
import numpy as np
from . import incoming_clock as w


class Incoming(unittest.TestCase):
    def test_incoming_identity(self):
        x = np.arange(0,128*48+1)/48
        angles = w.m.PAIRS["base"]
        q = w.packet(x,angles,12,.2)
        mask = x<=12
        z = np.stack([w.c.profile(x,a,1.,1.) for a in angles])
        np.testing.assert_allclose(q[:,:,mask],z[:,:,mask],atol=2.e-13,rtol=0.)
        self.assertLess(float(np.max(abs(q-z))),.001)

    def test_bump(self):
        x = np.array([-1.,0.,16.,32.,33.])
        np.testing.assert_allclose(w.bump(x),[0.,0.,1.,0.,0.])

    def test_zero_field(self):
        a = w.trial("base_plain_4_24",amp=0.)
        b = w.trial("base_exact_4_24",amp=0.)
        self.assertAlmostEqual(a["rate"],b["rate"],delta=2.e-12)
        self.assertLess(a["charge"],1.e-10)

    def test_standing_preparation(self):
        a = w.trial("base_crest_0_24")
        b = w.trial("base_abrupt_0_24")
        self.assertLess(a["rate"],.01*b["rate"])
