"""Cross the S2 clock substitution with independent fast and slow laser products."""
import math
from decimal import Decimal, localcontext
import unittest


class BeamTransfer(unittest.TestCase):
    def test_frequency_ratio_matches_direct_law(self):
        from . import clock_transfer as m
        from . import star
        # star.clock reconstructs A from a rounded f. Both calculations
        # must receive the same representable input before comparison.
        f = 1/(1+m.A)
        recovered = 1/f-1
        for obs in m.drift.instruments(0, 0, 0, 0):
            for name in star.LAWS:
                def factor(y):
                    v2 = math.tanh(y)**2
                    return float(star.clock(name, f, v2))*math.cosh(y)
                ratio = factor(obs["y1"])/factor(obs["y0"])
                self.assertAlmostEqual(m.predict(obs, recovered, name), (ratio-1)*1.e9, delta=2.e-6)
            self.assertEqual(m.predict(obs, m.A, "gr"), 0.)
            for name in star.BETA:
                self.assertEqual(m.predict(obs, 0., name), 0.)

    def test_nominal_unrounded_load_against_decimal(self):
        from . import clock_transfer as m
        from . import star
        with localcontext() as ctx:
            ctx.prec = 48
            a = Decimal.from_float(m.A)
            for name, coefficient in star.BETA.items():
                def factor(y):
                    speed = Decimal.from_float(math.tanh(y))
                    b = 1/(1-speed*speed).sqrt()-1
                    return (1+a)*(1+b)/(1+a+b+Decimal(2*coefficient)*(a*b).sqrt())
                for obs in m.drift.instruments(0, 0, 0, 0):
                    expected = (factor(obs["y1"])/factor(obs["y0"])-1)*10**9
                    self.assertAlmostEqual(m.predict(obs, m.A, name), float(expected), delta=2.e-10)

    def test_inverse_endpoints(self):
        from . import clock_transfer as m
        for obs in m.drift.instruments(0, 0, 0, 0):
            for eta in (0., 1.):
                for a in (m.A/2, m.A, 2*m.A):
                    lo, hi = m.interval(obs, a, eta, 0.)
                    self.assertLess(lo, 0.)
                    self.assertGreater(hi, 0.)
                    for b, z in ((lo, 2.), (hi, -2.)):
                        shift = m.ppb(obs, a, eta, b, 0.)
                        self.assertAlmostEqual((shift-obs["observed"])/obs["sigma"], z, places=9)

    def test_calibrated_references(self):
        from . import clock_transfer as m
        s, f = m.drift.instruments(0, 0, 0, 0)
        self.assertAlmostEqual(s["observed"], -.15371, delta=.0001)
        self.assertAlmostEqual(f["observed"], 1.47448, delta=.0001)
        for obs in (s, f):
            self.assertLess(abs(obs["observed"]), 2*obs["sigma"])
            self.assertLess(m.predict(obs, m.A, "p25"), -2*obs["sigma"])
            self.assertGreater(m.predict(obs, m.A, "m25"), 2*obs["sigma"])
