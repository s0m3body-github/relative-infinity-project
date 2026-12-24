"""Specify the normalization and independent matter check before the comparison."""
from fractions import Fraction as F
import unittest
from . import field


class WeakLink(unittest.TestCase):
    def test_exact_balance_on_all_five_polarizations(self):
        z = field.calibrate()
        self.assertEqual(z["axes"],F(2,5))
        self.assertEqual(z["average"],F(2,5))
        self.assertTrue(z["axis_defect"] and z["corner_defect"])
        self.assertEqual(z["reaction"],F(2,5))
        self.assertEqual(z["metric"],(F(4),F(-2)))

    def test_stationary_force_alone_does_not_determine_tensor(self):
        control = field.coefficients(F(1),F(1,2))
        self.assertEqual(control["clock"],F(1))
        self.assertNotEqual(control["reaction"],F(2,5))
        self.assertNotEqual(control["longitudinal"],0)

    def test_kinetic_stress_alone_fails(self):
        z = field.moments()
        self.assertTrue(z["identity"])
        self.assertGreater(z["missing"],0)
