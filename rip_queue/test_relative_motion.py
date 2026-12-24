"""Checks on the proposed change of relative kinetic energy."""

import unittest
import numpy as np
from . import relative_motion as rel
from .pair_affinity import calibration


class Relative(unittest.TestCase):
    def test_uniform_independent_orbitals(self):
        # <((p1-p2)/2)^2> = (a^2+b^2)/4 for an uncorrelated product.
        for a, b in [(1.0, 1.0), (0.55, 1.1)]:
            v = (a, b, 0.0)
            self.assertAlmostEqual(
                rel.element(v, v, None) / rel.overlap(v, v),
                (a * a + b * b) / 4,
                places=11,
            )
        # Exchanging both labels leaves the relative kinetic form invariant.
        x = (0.7, 0.8, -0.1)
        y = (1.0, 0.5, 0.1)
        self.assertAlmostEqual(
            rel.element(x, y, 1.0), rel.element(y, x, 1.0), places=12
        )
        self.assertAlmostEqual(
            rel.element(x, y, 1.0),
            rel.element((0.8, 0.7, -0.1), (0.5, 1.0, 0.1), 1.0),
            places=12,
        )

    def test_taper_and_variational_control(self):
        n, h = rel.matrices(16)
        e = rel.energy(n, h)
        self.assertAlmostEqual(e, calibration(16)["energy"], places=10)
        previous = np.zeros_like(n)
        for radius in (0.5, 1.0, 2.0, None):
            t = rel.operator(16, radius)
            self.assertGreaterEqual(np.linalg.eigvalsh(t - previous)[0], -1e-12)
            self.assertLess(rel.energy(n, h - 0.25 * t), e)
            self.assertGreater(rel.energy(n, h + 0.25 * t), e)
            previous = t
        self.assertLess(
            rel.energy(n, h - 0.25 * rel.operator(16, 2.0)), -0.5277511 - 0.00005
        )

    def test_exact_exponential_moments_against_gradient_integral(self):
        from flint import arb, ctx

        with ctx.workprec(176):
            for left, right in [
                ((1.075, 0.48, -0.10), (1.0, 1.0, 0.0)),
                ((1.0, 1.0, 0.0), (1.0, 1.0, 0.0)),
                ((1.0, 0.5, 0.1), (0.5, 1.0, 0.1)),
            ]:
                for radius in (0.25, 1.0, 3.0):
                    terms = rel.forms(
                        *[tuple(round(1000 * t) for t in v) for v in (left, right)],
                        arb(str(radius))
                    )
                    np.testing.assert_allclose(
                        [float(t) for t in terms],
                        (*rel.coulomb(left, right), rel.element(left, right, radius)),
                        rtol=1e-10,
                        atol=1e-16,
                    )

    def test_born_ceiling_and_frozen_hydride(self):

        row = rel.run(16, 1.0)
        self.assertAlmostEqual(row["kinetic_lower"], 0.000159631367879, places=10)
        self.assertLess(rel.born_limit(1.0, 0.30), 0.040)
        self.assertGreater(rel.born_limit(1.0, 0.30), 0.039)
        self.assertAlmostEqual(
            rel.born_limit(2.0, 0.30), 8 * rel.born_limit(1.0, 0.30), places=9
        )
