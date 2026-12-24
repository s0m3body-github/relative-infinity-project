"""Numerical checks for the optional coupled radial solve."""

import unittest
import numpy as np


class RadialSolve(unittest.TestCase):
    def test_free_match_and_coulomb_spectrum(self):
        from .radial import mesh, target
        from .scattering import partial

        g = mesh(36, 2, 9)
        t = target(g, (2, 1), 24, 1.0)
        self.assertLess(abs(t[0].energy + 0.5), 1e-6)
        self.assertLess(abs(t[2].energy + 0.125), 3e-5)
        for L in (0, 2, 12):
            out = partial(g, t, 100, L, interaction=False)
            self.assertLess(np.max(np.abs(out["S"])), 1e-5)

    def test_singlet_triplet_solutions_conserve_open_flux(self):
        from .radial import mesh, target
        from .scattering import partial

        g = mesh(36, 2, 9)
        t = target(g, (2, 1), 24, 1.0)
        for L in (0, 2):
            out = partial(g, t, 100, L)
            for row in out["S"]:
                outgoing = row.copy()
                outgoing[0] += 1
                self.assertAlmostEqual(sum(abs(outgoing) ** 2), 1, places=7)
            self.assertGreater(np.max(abs(out["S"][0] - out["S"][1])), 1e-5)

    def test_partial_born_has_the_same_phase_as_the_complete_charge_transform(self):
        from copy import deepcopy
        from .readout import amplitudes, archive, DATA

        run = deepcopy(archive(DATA / "nominal.json"))
        for partial in run["partials"]["54.4"].values():
            for column in partial["columns"]:
                column[2] = column[3] = [0, column[4]]
        exact = amplitudes(run, 54.4, 30, born_only=True)
        summed = amplitudes(run, 54.4, 30, topup=False)
        for (_, a), (_, b) in zip(summed, exact):
            self.assertLess(abs(a[0] / b[0] - 1), 0.025)

    def test_exchange_cutoff_at_the_fastest_incident_energy(self):
        from .radial import mesh, target, Coulomb
        from .scattering import partial

        grid = mesh(120, 2, 10)
        orbitals = target(grid, (8, 7, 5, 4), 28, 1)
        fields = Coulomb(grid, orbitals)
        full = partial(grid, orbitals, 200, 33, poisson=fields)
        direct = partial(grid, orbitals, 200, 33, poisson=fields, exchange=False)
        self.assertLess(np.max(np.abs(full["S"] - direct["S"])), 3.1e-6)
