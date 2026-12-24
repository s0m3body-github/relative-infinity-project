import unittest
from .shape_energy_scan import ENERGIES, ARCHIVED, GROUPS, derivative


class EnergyScan(unittest.TestCase):
    def test_exact_sector_partition_and_measured_centres(self):
        self.assertEqual([j for g in GROUPS for j in g],list(range(3,113)))
        self.assertTrue(ARCHIVED <= set(ENERGIES))
        self.assertEqual(ENERGIES,tuple(sorted(set(ENERGIES),key=float)))

    def test_centered_slope_uses_actual_energy_spacing(self):
        self.assertAlmostEqual(derivative(54.35,1.24,54.45,1.26),.2)
