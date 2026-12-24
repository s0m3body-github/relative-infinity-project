"""Source continuity and an independently driven wave."""
import unittest
from . import emitter as e


class Emitter(unittest.TestCase):
    def test_signed_conservation(self):
        for name in e.m.TABLES:
            z = e.conservation(name)
            self.assertLess(z["defect"],1.e-12)
            self.assertGreater(z["missing"],.01)

    def test_work_and_final_energy(self):
        for name in e.m.TABLES:
            for a in (2,3):
                z = e.emit(name,32,a,4,check=True)
                self.assertLess(z["balance"],1.e-10)
                self.assertLess(z["recurrence"],1.e-10)
                self.assertGreater(z["undefined"],0)

    def test_identity_across_polarizations(self):
        for name in ("faces","corners","angular"):
            z = e.emit(name,64,2,8)
            self.assertAlmostEqual(2*z["diagonal"]+3*z["off_diagonal"],2*z["unprojected"],places=10)
