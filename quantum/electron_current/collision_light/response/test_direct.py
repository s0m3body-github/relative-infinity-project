"""Both numerical factorizations solve the same finite scattering equations."""

import unittest
from unittest.mock import patch
import numpy as np
from .. import radial, scattering


class DirectExchange(unittest.TestCase):
    def test_interrupted_or_mislabeled_checkpoint_is_recomputed(self):
        import json
        from pathlib import Path
        from tempfile import TemporaryDirectory
        from .. import generate

        with TemporaryDirectory() as folder:
            path = Path(folder) / "100.0-0.json"
            self.assertIsNone(generate.checkpoint_row(path, 100.0, 0))
            path.write_bytes(b"")
            self.assertIsNone(generate.checkpoint_row(path, 100.0, 0))
            values = [[0, 0, [0.1, 0.2], [0.3, 0.4], 0.0]]
            row = ["100.0", 0, values, 1e-14, 0]
            path.write_text(json.dumps(row))
            self.assertEqual(generate.checkpoint_row(path, 100.0, 0), row)
            self.assertIsNone(generate.checkpoint_row(path, 100.0, 1))

    def test_intermediate_states_and_both_spin_signs(self):
        grid = radial.mesh(40, 2, 7)
        target = radial.target(grid, (5, 4, 2), 18, 1)
        for J in (0, 2):
            krylov = scattering.partial(grid, target, 100, J)
            direct = scattering.partial(grid, target, 100, J, direct_exchange=True)
            self.assertEqual(direct["methods"], ["direct", "direct"])
            self.assertEqual(krylov["methods"], ["gmres", "gmres"])
            np.testing.assert_allclose(direct["S"], krylov["S"], rtol=0, atol=5e-10)
            np.testing.assert_array_equal(krylov["born"], direct["born"])

    def test_umfpack_replays_the_same_krylov_and_direct_columns(self):
        from ..factorization import UMFPACK

        grid = radial.mesh(32, 2, 6)
        target = radial.target(grid, (4, 3, 2), 18, 1)
        baseline = scattering.partial(grid, target, 100, 2)
        for direct in (True, False):
            value = scattering.partial(
                grid, target, 100, 2, direct_exchange=direct, factorize=UMFPACK
            )
            np.testing.assert_allclose(value["S"], baseline["S"], rtol=0, atol=5e-10)

    def test_solver_fallback_retains_the_direct_columns_and_labels_both_spins(self):
        grid = radial.mesh(32, 2, 6)
        target = radial.target(grid, (4, 3, 2), 18, 1)
        direct = scattering.partial(grid, target, 100, 2, direct_exchange=True)
        with patch.object(scattering, "gmres", side_effect=lambda *a, **k: (k["x0"], 1)):
            recovered = scattering.partial(grid, target, 100, 2)
        self.assertEqual(recovered["methods"], ["direct-fallback", "direct-fallback"])
        np.testing.assert_allclose(recovered["S"], direct["S"], rtol=0, atol=5e-10)

    def test_retained_impulse_probability_and_bound_spectrum(self):
        from . import projection

        g = radial.mesh(120, 2, 10)
        states = radial.target(g, (8, 7, 5, 4), 28, 1)
        self.assertAlmostEqual(
            sum(projection.populations(g, states, 0).values()), 1, places=9
        )
        self.assertTrue(0 < sum(projection.populations(g, states, 2.64).values()) < 1)
        alpha, fsum = projection.dipole(g, states)
        self.assertTrue(4.4 < alpha < 4.51 and 0.98 < fsum < 1.001)
