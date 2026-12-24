"""Finite two-electron exchange tests before scoring any reserved observation."""

import unittest
from math import pi

import numpy as np

from . import approach_laws as previous
from . import pattern_exchange as pe


class Exchange(unittest.TestCase):
    def test_slow_limit_is_static_and_midpoint_flux_balances(self):
        static = np.array([[1.0, -1.0], [-1.0, 1.0]])
        np.testing.assert_array_equal(pe.line(0), static)
        np.testing.assert_allclose(pe.line(1e-8), static, atol=2e-15, rtol=0)
        np.testing.assert_allclose(
            pe.line(pi / 2), np.array([[0, -pi / 2], [-pi / 2, 0]]), atol=1e-15
        )
        with self.assertRaises(ValueError):
            pe.line(pi)
        # Reconstruct a length-one string from its endpoint displacements.
        a, b = 1 - 2j, -0.5 + 0.4j
        for x in (0.25, 2.4, 4.3):
            slope = x * (b - a * np.cos(x)) / np.sin(x)
            ends = pe.line(x) @ np.array([a, b])
            np.testing.assert_allclose(
                ends, [-slope, -a * x * np.sin(x) + slope * np.cos(x)]
            )
            self.assertAlmostEqual(np.imag(np.vdot([a, b], ends)), 0)
            for s in (1, 2, 4, 8):
                sub = pe.line(x / s) * s
                z = np.zeros((s + 1, s + 1))
                for i in range(s):
                    z[i : i + 2, i : i + 2] += sub
                left = z[np.ix_([0, s], [0, s])]
                off = z[[0, s], 1:s]
                np.testing.assert_allclose(
                    left - off @ np.linalg.solve(z[1:s, 1:s], off.T),
                    pe.line(x),
                    atol=1e-12,
                )

    def test_pattern_versus_density(self):
        equal = np.ones(12, complex)
        opposite = equal.copy()
        opposite[6:] = -1
        for mode, sign in (("bridge", 1), ("bridge", -1)):
            law = pe.Law(mode, 4, 0, sign, "scalar", "shared")
            k = pe.radial(law, 54.4)
            self.assertAlmostEqual(
                np.linalg.norm(k @ (equal if sign == 1 else opposite)), 0.0
            )
            self.assertGreater(
                np.linalg.norm(k @ (opposite if sign == 1 else equal)), 0.0
            )
        k = pe.radial(pe.Law("overlap", 4, 0, 1, "scalar", "shared"), 54.4)
        self.assertAlmostEqual(
            np.vdot(equal, k @ equal), np.vdot(opposite, k @ opposite)
        )

    def test_current_product_changes_sign_under_relative_reversal(self):
        k = pe.radial(pe.Law("current", 4, 0, 1, "scalar", "shared"), 54.4)

        def value(u, v):
            z = np.kron([1, 1j * u], np.exp(1j * v * np.arange(6)))
            return float(np.vdot(z, k @ z).real)

        self.assertGreater(value(1, 1), 0)
        self.assertAlmostEqual(value(1, 1), -value(1, -1))
        self.assertAlmostEqual(value(1, 1), value(-1, -1))
        self.assertAlmostEqual(value(0, 1), 0)
        self.assertAlmostEqual(value(1, 0), 0)

    def test_match_static_reference_and_conservation_symmetry(self):
        for j in (3, 7, 12):
            law = pe.Law("bridge", 0, 0, 1, "scalar", "shared")
            np.testing.assert_allclose(
                pe.kernel(law, j, 50),
                previous.kernel(j, "difference-scalar"),
                atol=1e-14,
            )
            law = pe.Law("core", 0, 0, 1, "dipole", "shared")
            np.testing.assert_allclose(
                pe.kernel(law, j, 50), previous.kernel(j, "core-dipole"), atol=1e-14
            )
        modes = set()
        for law in pe.design():
            k = pe.kernel(law, 4, 54.4)
            self.assertTrue(np.all(np.isfinite(k)))
            np.testing.assert_array_equal(k, k.transpose(0, 2, 1))
            self.assertTrue(np.isrealobj(k))
            modes.add(law.mode)
        self.assertTrue(
            {"overlap", "current", "bridge", "core-chain", "outer-chain", "store"}
            <= modes
        )
        self.assertEqual(len(pe.design()), len(set(pe.design())))

    def test_fast_solution_includes_all_open_exits(self):
        rng = np.random.default_rng(42)

        def rand(*shape):
            return rng.normal(size=shape) + 1j * rng.normal(size=shape)

        packet = {
            "green": rand(2, 36, 36),
            "incident": rand(2, 36),
            "outgoing": rand(2, 12, 36),
        }
        for law in pe.design()[::37]:
            k = pe.kernel(law, 3, 100)
            f = np.linspace(-0.2, 0.2, 9)
            np.testing.assert_allclose(
                pe.response(packet, k, f),
                previous.response(packet, k, f),
                atol=1e-11,
                rtol=1e-11,
            )
