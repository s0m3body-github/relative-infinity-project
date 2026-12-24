"""Conservation and unchanged calibration precede any assessment of fit."""
import unittest
from . import crossing as c


class Crossing(unittest.TestCase):
    def test_closure_is_a_separate_constraint(self):
        for e in (0., .3, .61):
            row = c.wave(e, .0005, 8192)
            self.assertLess(row["dc"], 1.e-12)
            self.assertAlmostEqual(row["instant_dc"]/(.0005*c.np.pi), 7*e**2, delta=.002)
            if e:
                self.assertGreater(row["instant_dc"], 1.e-4)
            else:
                self.assertAlmostEqual(row["forward"],1.)
                self.assertLess(row["reverse"],row["fixed"])

    def test_rate_has_no_observation_input(self):
        for n in c.old.NAMES:
            b = c.binary(n)
            rec = c.old.entry(n,"crossing")
            self.assertAlmostEqual(b.crossing, rec["seconds"], places=9)
            self.assertAlmostEqual(b.power_ratio(), c.wave(b.e,b.crossing/b.period,8192)["forward"], places=11)
            self.assertAlmostEqual(1.e15*b.rate()/b.power_ratio(),
                                   rec["conservative_inputs"]["central"], delta=.00001)

    def test_nonzero_sideband_despite_uncertainty(self):
        for name in c.old.NAMES:
            for kind in c.old.KINDS:
                limits, dc = c.bounds(c.old.settings(name,c.old.entry(name,kind)))
                self.assertLess(limits.high,1)
                if kind=="crossing":
                    self.assertGreater(dc,0)
                else:
                    self.assertLess(limits.high,.999)
