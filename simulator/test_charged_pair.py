"""Static joint field and clock inference. The pair records are synthetic."""

from fractions import Fraction as F
import math
import unittest

from foundations.five_dimensional_model.clock_and_fall.charged_pair import (
    experiment as ex,
)


class PairExperiment(unittest.TestCase):
    def test_existing_two_clocks(self):
        r, t, a, tide = ex.target()
        self.assertAlmostEqual(r, 0.85)
        self.assertAlmostEqual(t, 7.979334616213599)
        self.assertAlmostEqual(a, math.sqrt(15) / 289)
        self.assertAlmostEqual(tide, 0.128)
        for h, u in [(0.25, 0.25), (0.5, 3 / 7)]:
            row = ex.match(h, r, t)
            self.assertAlmostEqual(row["u"], u)
            if h == 0.25:
                self.assertAlmostEqual(row["s"], 1.0)
                self.assertAlmostEqual(row["a"], a)
            else:
                self.assertGreater(abs(row["a"] - a), 0.01)

    def test_controls_and_alternatives(self):
        r, t, a, tide = ex.target()
        for d, p, k in [(1, 0, 1), (2, 0, 1), (1, 0.6, 1), (2, 0.5, 1), (1, 0, 0)]:
            result = ex.recover(r, t, a, d, p, k, 512)
            self.assertAlmostEqual(result["a"], a, places=12)
            if (d == 1 or p == 0) and k == 1:
                self.assertAlmostEqual(result["tide"], tide, places=10)
            else:
                self.assertGreater(abs(result["tide"] - tide), 0.001)
        with self.assertRaises(ValueError):
            ex.match(0.9, r, t)
        with self.assertRaises(ValueError):
            ex.recover(r, t, 100, 1, 0, 1, 64)


class Followup(unittest.TestCase):
    def test_four_matches(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.followup import (
            joint,
        )

        row = joint(0, 0.5)
        self.assertTrue(1 < row["d"] < 2)
        self.assertAlmostEqual(row["tide"], 0.128, places=9)
        self.assertAlmostEqual(row["a"], ex.target()[2], places=11)

    def test_trace_and_orientation(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.followup import (
            local,
        )

        for k in (0, 0.5, 1, 2):
            for point in [(0, 2, 0), (0.25, 0.5, -0.1)]:
                result = local(k, point, 0.0005, 0.25)
                self.assertAlmostEqual(result["trace_ratio"], k, places=4)
        pair = local(1, (0, 0, 0), 0.0005, 0)
        cross = local(1, (0, 0, 0), 0.0005, 0.5)
        self.assertAlmostEqual(pair["tides"][1], 0.128, places=6)
        self.assertAlmostEqual(pair["tides"][1], cross["tides"][1], places=9)
        self.assertAlmostEqual(pair["tides"][0], -0.256, places=6)
        self.assertAlmostEqual(cross["tides"][0], -0.064, places=6)


class JointField(unittest.TestCase):
    def test_exact_cycle_subdivision_and_reversal(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.field import (
            balanced,
        )

        edges = [(1, 0, 2), (2, 0, 1), (1, 2, 1)]
        h, d, w = balanced([1, 1], edges)
        self.assertEqual(h, [1, F(8, 5), F(9, 5)])
        self.assertEqual(d, [F(6, 5), F(4, 5), F(-1, 5)])
        self.assertEqual(w, 2)
        ref = balanced([1, 1, 0], edges[:2] + [(1, 3, 2), (2, 3, 2)])
        self.assertEqual(ref, (h + [F(17, 10)], d[:2] + [F(-1, 5), F(1, 5)], w))
        with self.assertRaises(ValueError):
            balanced([1, 1], edges[:1])

    def test_two_balanced_shells(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.field import (
            balanced,
        )

        edges = [(1, 0, 2), (2, 1, 2), (3, 2, 1)]
        outer = balanced([1, 0, 0], edges)
        inner = balanced([0, 1, 0], edges)
        self.assertEqual(outer[0][1], inner[0][1])
        self.assertEqual((outer[1][-1], inner[1][-1]), (0, 0))
        self.assertEqual(1 / outer[0][-1], F(2, 3))
        self.assertEqual(1 / inner[0][-1], F(1, 2))

    def test_off_balance_work_and_voltage(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.field import (
            link,
        )

        for hi, hj, d, length, k, sk in [
            (1, math.exp(2), 0, 1, 4, math.sinh(2) / 2),
            (2, 1, 1, 1, 0, 1),
            (1, 1, 2, 2 * math.pi / 3, -1, math.sqrt(3) / 2),
            (math.sinh(1), math.sinh(2), -1, 1, 1, math.sinh(1)),
        ]:
            work, voltage = link(hi, hj, d, length)
            self.assertAlmostEqual(
                work, k * length / 2 + d**2 * sk / (hi * hj), places=11
            )
            self.assertAlmostEqual(voltage, d * sk / (hi * hj), places=11)
        whole = link(1, 1, 2, 2 * math.pi / 3)
        half = link(1, 2, 2, math.pi / 3)
        for v, w in zip(whole, half):
            self.assertAlmostEqual(v, 2 * w, places=11)


class Measurements(unittest.TestCase):
    def test_solar(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.solar import (
            compare,
        )

        summary, rows = compare()
        self.assertEqual(len(rows), 69)
        self.assertAlmostEqual(summary["common_chi2"], 74.640189484028, places=8)
        self.assertTrue(-1.2e9 < summary["forced_amp_e18"] < -1.1e9)
        self.assertTrue(1e-9 < summary["slope"] < 4e-9)
        self.assertTrue(2e-9 < summary["error"] < 4e-9)
        self.assertGreater(summary["contrast"]["widths"], 1e7)
        self.assertTrue(all(r["common_residual"] == r["gr_residual"] for r in rows))

    def test_certified_example(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.bounds import (
            enclosure,
        )

        result = enclosure()
        for key, z in [("h", 0.25), ("u", 0.25), ("b", math.sqrt(15)), ("s", 1.0)]:
            lo, hi = result[key]
            self.assertLess(lo, z)
            self.assertGreater(hi, z)
            self.assertLess(hi - lo, 0.001)

    def test_self_consistent_neutral_exterior(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.solar import (
            shifts,
        )

        for radius in (F(1), F("0.983"), F("1.017")):
            imposed, variational = shifts(radius)
            self.assertLess(abs(float(imposed - variational)), 10.0)
            if radius == 1:
                self.assertEqual((imposed, variational), (0, 0))
            else:
                self.assertGreater(abs(variational), abs(imposed))


class AngularAmbiguity(unittest.TestCase):
    def test_equal_radar(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.polygon import (
            direct,
            bounds,
        )

        for n in (4, 8):
            lo, hi = bounds(n, F(1))
            self.assertTrue(0 < lo < hi < F(1, 100))
            result = direct(n, F(1), 32)
            self.assertLess(result["vertex"], result["gap"])
            self.assertTrue(lo < result["contrast"] < hi)
        with self.assertRaises(ValueError):
            bounds(4, F(3, 2))

    def test_resolution_at_half_radius(self):
        from foundations.five_dimensional_model.clock_and_fall.charged_pair.polygon import (
            bounds,
        )

        self.assertGreater(bounds(32, F(5, 4))[0], F(1, 10**18))
        self.assertLess(bounds(64, F(5, 4))[1], F(1, 10**18))
