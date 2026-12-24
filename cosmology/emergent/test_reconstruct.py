"""Reconstruct rulers and radar from local phase gradients rather than clock traces."""
import unittest
import numpy as np
from . import reconstruct as m, carrier as c


class Reconstruction(unittest.TestCase):
    def test_instantaneous_pde_and_scale(self):
        for eta in (0.,1.):
            s = c.initial(48,"base","low",eta,.5)
            s.unit = np.exp(2j*np.pi*s.x/c.LENGTH)
            exact_q = 4*np.array(c.ANGLES["base"])
            data = m.read(s,exact_q)
            np.testing.assert_allclose(data["law"],data["frozen"],rtol=0.,atol=2.e-10)
            np.testing.assert_allclose(data["ruler"],data["frozen"],rtol=0.,atol=2.e-10)
            s.z[1] *= np.exp(.72j)
            np.testing.assert_allclose(m.read(s,exact_q)["law"],data["law"],rtol=0.,atol=2.e-13)

    def test_truncated_charge_preserves_old_failure(self):
        s = c.initial(48,"base","low",1.,.5)
        s.unit = np.exp(2j*np.pi*s.x/c.LENGTH)
        q = c.charge(s)
        old = m.read(s,q)
        self.assertGreater(abs(old["ruler"][0]-old["frozen"][0]),2.e-10)
        self.assertLess(q[0],2.4)
        a = .9*np.array(c.ANGLES["base"])
        ratio = (1-np.cos(a))/(1-np.cos(.9*q/4))
        np.testing.assert_allclose(old["ruler"]/old["frozen"],ratio,rtol=0.,atol=5.e-15)

    def test_signal_geometry_and_ratio(self):
        t = np.arange(0.,240.125,.125)
        r = np.c_[.8+.002*t,.5+.00125*t]
        phase = m.accumulate(t,r)
        expected = (.8*t+.001*t*t)/(2*np.pi)
        np.testing.assert_allclose(phase[:,0],expected,atol=1.e-12)
        launches = m.times(t,phase)
        ratio = m.relative(t,phase,launches)
        self.assertLess(float(abs(ratio).max()),1.e-12)
        values = m.range_count(t,phase[:,0],launches[:5])
        self.assertAlmostEqual(values[0],(.8*96+.001*96*96)/(4*np.pi))
        self.assertGreater(values[4],values[0])

    def test_old_warning_and_observation(self):
        old = m.OLD["groups"]["base_low_0_mid"]["96"]
        self.assertAlmostEqual(old["summary"]["values"][2],.021196945555096214)
        self.assertAlmostEqual(old["summary"]["mid_width"],.9455340824204398)
        self.assertIn("broad_gradient_0_weak_96",m.OLD["warnings"])
