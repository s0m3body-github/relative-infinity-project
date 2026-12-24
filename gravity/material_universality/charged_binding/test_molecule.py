"""Independent checks for the three-body variational calculation in the SciPy environment."""

import unittest


class Molecule(unittest.TestCase):
    def test_nonadiabatic_molecular_states(self):
        from .molecule import solve

        for ion in ("H2+", "HD+"):
            small = solve(ion, 1)
            large = solve(ion, 2)
            self.assertLess(large["energy_hartree"], small["energy_hartree"])
            self.assertTrue(-0.601 < large["energy_hartree"] < -0.596)
            self.assertLess(abs(large["virial_hartree"]), 0.005)
