"""Independent checks of the reciprocal exit basis used in the pair density."""

import unittest
from pathlib import Path
import numpy as np
from ... import generate, radial
from ..spectral_target import solve
from . import coupled_exit, distortion, radial_wave


class CoupledExitTests(unittest.TestCase):
    def test_exact_rotated_square_wells(self):
        grid = radial.mesh(44, 1, 12)
        k, radius = 1.25, 2.0
        inside = (1.8, 1.4)
        rotation = np.array([[0.8, -0.6], [0.6, 0.8]])
        wells = rotation @ np.diag([(k * k - q * q) / 2 for q in inside]) @ rotation.T
        window = (grid.r < radius) + 0.5 * (grid.r == radius)
        potential = wells[:, :, None] * window
        _, smatrix = coupled_exit.regular(grid, (k, k), (0, 0), potential)
        exact = (
            rotation
            @ np.diag([radial_wave.well_s_matrix(k, q, radius) for q in inside])
            @ rotation.T
        )
        np.testing.assert_allclose(smatrix, exact, atol=1e-10, rtol=0)
        np.testing.assert_allclose(smatrix.conj().T @ smatrix, np.eye(2), atol=1e-10)
        np.testing.assert_allclose(smatrix.T, smatrix, atol=1e-11)

    def test_zero_dipole_recovers_both_legacy_pair_generators(self):
        generate.initialize(solve.configuration(12, 40, Path("build")))
        signature = (generate.TARGET, 54.4, 1, (4, 3))
        old = distortion.Kernel(*signature, "channel", (44, 2, 10), True)
        new = coupled_exit.Kernel(*signature, mesh=(44, 2, 10), coupling=0)
        from .recovery import open_labels

        for j in (0, 4, 16, 112):
            labels = open_labels(54.4, j)[1:]
            for x, y in zip(
                old.matrices(j, labels), new.matrices(j, labels), strict=True
            ):
                np.testing.assert_allclose(y, x, rtol=0, atol=3e-12)

    def test_reciprocal_mixing_positive_pair_and_spin_exchange(self):
        generate.initialize(solve.configuration(12, 40, Path("build")))
        from .recovery import open_labels

        kernel = coupled_exit.Kernel(generate.TARGET, 54.4, 1, (4, 3), mesh=(44, 2, 10))
        labels = open_labels(54.4, 4)[1:]
        singlet, triplet = kernel.matrices(4, labels)
        self.assertGreater(kernel.max_conversion, 0.01)
        self.assertLess(kernel.max_reciprocity, 1e-8)
        self.assertLess(kernel.max_flux, 1e-7)
        for g in (singlet, triplet):
            np.testing.assert_allclose(g, g.conj().T, atol=1e-13)
            self.assertGreater(np.linalg.eigvalsh(g)[0], -2e-12)
        self.assertGreater(np.linalg.norm(singlet - triplet), 1e-4)
