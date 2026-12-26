from unittest import TestCase
from . import loop


class Replacement(TestCase):
    def test_mask_is_not_replacement(self):
        for early in (False, True):
            for cut in ("out", "back"):
                for g in (0, 1):
                    a = loop.trial(0, g, early, cut=cut)
                    b = loop.trial(0, g, early, cut=cut, method="mask")
                    self.assertAlmostEqual(a["decision"], b["decision"])
                    self.assertAlmostEqual(a["return"], .5 if early else 1)
                    self.assertAlmostEqual(b["return"], 1.)
                    self.assertAlmostEqual(b["blank"], 1.)

    def test_phase_inversion(self):
        for g in (0, 1):
            self.assertAlmostEqual(loop.trial(0, g, True, cut="out",
                                              method="minus")["return"], 0.)

    def test_trigger_only(self):
        for kind in ("passive", "oneway"):
            for cut in ("out", "back"):
                z = loop.trial(1, 0, True, kind=kind, cut=cut)
                self.assertAlmostEqual(z["return"], 1.)
