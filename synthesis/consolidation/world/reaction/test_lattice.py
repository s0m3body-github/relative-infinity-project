"""One weight table for the angular average, force and the wave operator."""
from fractions import Fraction as F
import unittest
from . import lattice as m


class Lattice(unittest.TestCase):
    def test_conflict_and_repair(self):
        for name in ("faces","corners","middle"):
            z = m.moments(name)
            self.assertEqual(z["angular"],0)
            self.assertEqual(z["gradient"],0)
            self.assertGreater(z["sixth"],0)
        self.assertEqual(m.moments("angular")["angular"],0)
        self.assertNotEqual(m.moments("angular")["gradient"],0)
        self.assertEqual(m.moments("spatial")["gradient"],0)
        self.assertNotEqual(m.moments("spatial")["angular"],0)

    def test_signals_and_acceleration(self):
        for name in m.TABLES:
            for shape in ("step","pulse"):
                z = m.run(name,32,2,shape,direct=True)
                self.assertLess(z["spatial_check"],1.e-10)

    def test_cubic_weights_and_stability(self):
        for name,weights in m.TABLES.items():
            self.assertEqual(sum(weights),1)
            self.assertGreaterEqual(min(weights),0)
            self.assertLessEqual(12*sum(w/s for s,w in enumerate(weights,1)),12)
