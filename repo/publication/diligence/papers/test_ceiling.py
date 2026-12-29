"""Regression cases for the quantum upper bound and the noisy counterexample."""

import unittest
import numpy as np
from flint import fmpq
from . import scope, attainment, bancal, ceiling as c


class Ceiling(unittest.TestCase):
    def test_only_one_violation(self):
        q, den = attainment.integers(attainment.COUNTER)
        m = scope.MAP.reshape(256, 81).astype(object)
        raw = (16 * q.ravel()) @ m
        norm = (m * m).sum(axis=0)
        self.assertFalse(any(raw % norm))
        values = scope.orbit().astype(object) @ (raw // norm)
        self.assertEqual(sum(v > 7 * den for v in values), 1)
        self.assertEqual(203 * max(values), 1431 * den)
        self.assertLess(19 * max(values), 140 * den)
        cost = attainment.cluster_floor(attainment.quantum(attainment.COUNTER))
        self.assertEqual((19 * cost - fmpq(6, 8)) * fmpq(1, 20), fmpq(1613, 32480))
        noisy = 0.95 * q.astype(float) / den + 0.05 / 16
        self.assertAlmostEqual(scope.solve(noisy)[0], 1613 / 32480)
        self.assertAlmostEqual(
            bancal.best(noisy, hide_pair=True)[1]["objective"], 1613 / 32480
        )

    def test_vertex_slack(self):
        vertices = list(c.vertices())
        self.assertEqual(len(vertices), 24)
        for q in vertices:
            e = c.correlation(q)
            for s in c.SIGNS:
                v = (s * e).sum() - 2
                for y, z, b, d in bancal.bits(4):
                    if (-1) ** (b + d) == s[y, z]:
                        self.assertGreaterEqual(4 * q[y, z, b, d], v)
            out = c.localize(q)
            self.assertLessEqual(c.maximum(c.correlation(out)), 2 + 1e-14)
            self.assertGreaterEqual(out.min(), 0)
            for axis in (2, 3):
                np.testing.assert_allclose(q.sum(axis=axis), out.sum(axis=axis))

    def test_affine_obstruction(self):
        for s in c.SIGNS:
            q = (1 + s[:, :, None, None] * c.PARITY / np.sqrt(2)) / 4
            out = c.localize(q)
            np.testing.assert_allclose(c.correlation(out), s / 2, atol=1e-14)
            self.assertAlmostEqual(c.error(q, out), c.CAP)
        for q in list(c.vertices())[:16]:
            self.assertAlmostEqual(c.error(q, c.localize(q)), c.CAP)

    def test_examples(self):
        for q in (
            bancal.born(),
            attainment.quantum(attainment.HIGH).astype(float),
            attainment.quantum(attainment.COUNTER).astype(float),
            scope.cluster(),
        ):
            p = c.complete(q)
            self.assertGreaterEqual(p.min(), -1e-13)
            for i in (5, 6):
                np.testing.assert_allclose(
                    p.sum(axis=i), q.sum(axis=i), atol=1e-13, rtol=0
                )
            self.assertLessEqual(bancal.signal(p)["maximum"], c.CAP + 1e-13)
            self.assertLessEqual(scope.solve(q)[0], bancal.signal(p)["maximum"] + 1e-10)
            for x, w, a, d in bancal.bits(4):
                t = p[x, :, :, w, a, :, :, d]
                self.assertLessEqual(
                    c.maximum(c.correlation(t)), 2 * t[0, 0].sum() + 1e-13
                )
        self.assertAlmostEqual(
            bancal.signal(c.complete(scope.cluster()))["maximum"], c.CLUSTER
        )

    def test_exact_supports(self):
        self.assertEqual(attainment.verify()["zx"]["coefficients"][0], "149/1624")

    def test_strategy_can_waste_the_whole_bound(self):
        q = c.steering_control()
        self.assertAlmostEqual(bancal.signal(q)["maximum"], 0)
        self.assertAlmostEqual(bancal.signal(c.complete(q))["maximum"], c.CAP)
        self.assertAlmostEqual(bancal.signal(bancal.disconnected(q))["maximum"], 0)
        self.assertAlmostEqual(scope.solve(q)[0], 0)
        self.assertAlmostEqual(bancal.best(q)[1]["objective"], 0)

    def test_rejects_superquantum_conditionals(self):
        q = np.zeros((2,) * 8)
        q[:, :, :, :, 0, :, :, 0] = list(c.vertices())[-1][None, :, :, None, :, :]
        with self.assertRaises(ValueError):
            c.complete(q)

    def test_candidate_endpoints_and_lost_controls(self):
        from .selection import g, local, change, MODES

        for mode in MODES:
            self.assertAlmostEqual(
                local([1.0, 0.0, np.pi / 2, np.pi / 4, -np.pi / 4], mode), 2.0
            )
            self.assertAlmostEqual(
                change([0.5, 1.0, 0.0, 1.0, np.pi, np.pi / 2], mode), g(1.0, mode)
            )
            self.assertAlmostEqual(
                change([0.5, 2**-0.5, 0.0, 2**-0.5, np.pi, np.pi / 2], mode), 1.0
            )
        self.assertGreater(
            local([1.0, 1.14206, 2.97957, 2.32753, 0.49001], "clip"), 2.009
        )
        self.assertGreater(
            change([0.5, 0.605, -0.92104, 0.605, 2.22056, 1.29953], "rational"), 1.035
        )

    def test_change_matches_matrix_trace_norm(self):
        from .selection import g, change, MODES

        z = np.diag([1.0, -1.0])
        x = np.fliplr(np.eye(2))

        def direction(t):
            return np.cos(t) * z + np.sin(t) * x

        rng = np.random.default_rng(515)
        for mode in MODES:
            for _ in range(50):
                p, r, s = rng.random(3)
                a, b, t = rng.uniform(-np.pi, np.pi, 3)
                plus = p * (np.eye(2) + r * direction(a)) / 2
                minus = (1 - p) * (np.eye(2) + s * direction(b)) / 2

                def operator(angle):
                    h = np.zeros((2, 2))
                    for sign in (-1, 1):
                        proj = (np.eye(2) + sign * direction(angle)) / 2
                        value = np.trace(proj @ (plus - minus)) / np.trace(
                            proj @ (plus + minus)
                        )
                        h += g(value, mode) * proj
                    return h

                diff = operator(0.0) - operator(t)
                bound = 0.0
                for mat in (plus, minus):
                    values, basis = np.linalg.eigh(mat)
                    root = (basis * np.sqrt(values)) @ basis.T
                    bound += abs(np.linalg.eigvalsh(root @ diff @ root)).sum()
                self.assertAlmostEqual(
                    bound, change([p, r, a, s, b, t], mode), places=11
                )
