import unittest
from math import expm1
from . import phase


class Phase(unittest.TestCase):
    def test_blind(self):
        for n in (1,3,5,7):
            self.assertEqual(phase.sectors(n,.1,0.)["distance"],0.)
            self.assertGreater(phase.sectors(n,.1,.01)["distance"],0.)

    def test_ports(self):
        for mu in (.001,.01,.1,1.):
            for z in (phase.sectors(2,mu,0.),phase.sectors(1,mu,mu)):
                self.assertAlmostEqual(z["distance"],-expm1(-2*mu))
                self.assertAlmostEqual(z["penalty"],z["distance"])
                self.assertLess(z["tail"],1e-14)

    def test_recurrence(self):
        for n in range(1,5):
            self.assertLess(phase.compare(n,.2,.3),1e-13)
