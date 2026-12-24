"""The zero-frequency tangent and a passive drive constrain the harmonic response."""
import unittest
from . import frequency as f


class Harmonic(unittest.TestCase):
    def test_endpoint_failure_and_phase_profile(self):
        broken = f.solve("inferred",384,144,0.,False,bordered=False)
        self.assertGreater(broken["tail"],1.e-7)
        correct = f.solve("inferred",384,144,0.,False)
        self.assertLess(correct["gauge"],1.e-10)
        self.assertLess(correct["phase_profile"],1.e-9)
        self.assertLess(correct["tail"],1.e-9)

    def test_static(self):
        for level in ("inferred","old","left"):
            z = f.solve(level,384,112,0.,False)
            self.assertLess(z["static_error"],1.e-10)
            self.assertLess(z["tail"],1.e-8)

    def test_real_and_complex(self):
        for opened in (True,False):
            z = f.solve("inferred",384,112,.04,opened)
            self.assertLess(z["tail"],1.e-8)
            if opened:
                self.assertGreater(z["radiation"],0.)
            else:
                self.assertLess(abs(z["difference"][1]),1.e-12)

    def test_zero_field_source(self):
        z = f.solve("passive",384,112,.08,True)
        self.assertEqual(z["radiation"],0.)
        self.assertEqual(z["field"],0.)
