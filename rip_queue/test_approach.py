"""Entrance and exit propagation through the same local pair perturbation."""

import unittest
import numpy as np
from simulator.job_budget import enter
from quantum.electron_current.collision_light import radial, scattering
from . import approach


class TestPair(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        enter(exclusive=True)
        cls.grid = radial.mesh(40, 2, 6)
        cls.atom = radial.target(cls.grid, (4, 3, 2), 22, 1.0, bound_shell=3)
        cls.pot = radial.Coulomb(cls.grid, cls.atom)

    def test_resonance_grid(self):
        both = [approach.tasks("peak", s) for s in (0, 1)]
        self.assertEqual([jobs[0] for jobs in both], [(34, 54.51, 8), (36, 54.51, 8)])
        self.assertEqual(len(set(both[0] + both[1])), 18)
        for jobs in both:
            self.assertEqual({j for _, e, j in jobs if e == 54.51}, set(range(3, 9)))

    def test_exact_orbital_reproduces_legacy_probes(self):
        for j, index in [(1, 4), (2, 7)]:
            first, second = self.atom[0], self.atom[index]
            probes = approach.columns(
                self.atom,
                j,
                self.pot.ncut,
                [(first.l, second.l, first.wave, second.wave)],
            )
            before = scattering.partial(
                self.grid, self.atom, 54.4, j, direct_exchange=True, pair_modes=(index,)
            )
            after = scattering.partial(
                self.grid, self.atom, 54.4, j, direct_exchange=True, pair_probes=probes
            )
            for s in (0, 1):
                for k, v in before["pair_response"][s].items():
                    np.testing.assert_allclose(
                        v, after["pair_response"][s][k], atol=2e-10, rtol=0
                    )

    def test_direct_and_reduced_spin_columns(self):
        args = dict(direct_exchange=True, poisson=self.pot)
        j = 4
        probes = approach.packets(self.grid, self.atom, j, self.pot.ncut)
        n = probes.shape[-1]
        rng = np.random.default_rng(42)
        k = rng.normal(size=(n, n)) * 0.04
        k = k + k.T
        base = scattering.partial(self.grid, self.atom, 54.4, j, **args)
        free = scattering.partial(
            self.grid, self.atom, 54.4, j, pair_probes=probes, **args
        )
        full = scattering.partial(
            self.grid,
            self.atom,
            54.4,
            j,
            pair_probes=probes,
            pair_matrices=(k, -k),
            **args
        )
        np.testing.assert_allclose(base["S"], free["S"], atol=1e-10, rtol=0)
        for spin, mat in enumerate((k, -k)):
            d = free["pair_response"][spin]
            np.testing.assert_allclose(d["green"].T, d["green"], atol=1e-10)
            pred = base["S"][spin] + approach.change(d, mat)
            np.testing.assert_allclose(pred, full["S"][spin], atol=2e-10, rtol=0)
            pred[0] += 1
            self.assertAlmostEqual(float(np.vdot(pred, pred).real), 1.0, places=8)
        with self.assertRaises(ValueError):
            scattering.partial(
                self.grid, self.atom, 54.4, j, pair_probes=probes[0], **args
            )
        with self.assertRaises(ValueError):
            scattering.partial(
                self.grid,
                self.atom,
                54.4,
                j,
                pair_probes=probes,
                pair_matrices=(k, k + np.triu(k)),
                **args
            )
