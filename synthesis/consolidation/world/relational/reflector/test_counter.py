"""Check the readout without consulting any prior clock or hit time."""
import unittest
from .counter import cross, observe


class Counter(unittest.TestCase):
    def test_arm_and_rearm(self):
        self.assertEqual(cross(0.,2.e-7,False,1.e-7),.5)
        self.assertEqual(cross(2.e-7,2.e-8,True,1.e-7),-1.)
        self.assertAlmostEqual(cross(2.e-8,0.,True,1.e-7),.5)
        self.assertEqual(cross(2.e-8,0.,False,1.e-7),-1.)

    def test_no_return(self):
        z = observe(128,0.,128)
        self.assertEqual(z["events"]["primary"]["ticks"],[])
        self.assertLess(z["energy_error"],1.e-5)
