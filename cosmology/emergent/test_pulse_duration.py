"""Closed-cycle timing and sign controls."""
import unittest
from . import pulse_duration as p
import numpy as np


class Duration(unittest.TestCase):
    def test_derivative_integrals(self):
        for shape in ("wave","hump"):
            x = np.arange(16385)/16384
            f = np.sin(np.pi*x)**2
            if shape=="wave":
                f *= np.cos(4*np.pi*x)
            self.assertAlmostEqual(np.sum(f[:-1]**2)/16384,p.F2[shape],places=11)
            self.assertAlmostEqual(np.sum(np.diff(f)**2)*16384,p.J[shape],delta=1.e-5)
        self.assertAlmostEqual(p.static("passive",.005),0.,delta=1.e-9)

    def test_recover_old_even(self):
        data = p.experiment({},128,"wave","inferred",96)
        self.assertAlmostEqual(data["even"]["128"],.000006086459194420968,delta=1.e-13)

    def test_baselines(self):
        y = p.archive()
        for n in (24,48,96):
            a = y[f"384_inferred_512_wave_zero_{n}"]["record"]
            b = y[f"384_inferred_128_wave_zero_{n}"]["record"]
            np.testing.assert_allclose(a[:len(b)],b,atol=2.e-11,rtol=0.)
