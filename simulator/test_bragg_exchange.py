import math
import unittest

from foundations.five_dimensional_model.clock_and_fall.ring import phase
from foundations.five_dimensional_model.clock_and_fall.ring.timing import (
    bragg_exchange as b,
)


class FiniteOpticalExchange(unittest.TestCase):
    def test_published_phase_step_compares_the_same_crosses_at_both_timings(self):
        from foundations.five_dimensional_model.clock_and_fall.ring.timing import (
            cheinet,
        )

        result = cheinet.score()
        main, inset = (result["summary"][key] for key in ("main", "inset"))
        self.assertEqual(main["pulse"]["count"], 256)
        self.assertEqual(inset["pulse"]["count"], 61)
        self.assertEqual(inset["printed"]["count"], 41)
        self.assertLess(inset["pulse"]["rms"], 0.024)
        self.assertGreater(inset["instantaneous"]["rms"], 0.18)
        self.assertGreater(inset["text_time_pulse"]["rms"], 0.27)
        row = min(
            (r for r in result["readings"] if r["panel"] == "inset"),
            key=lambda r: abs(r["time_us"] + 4990),
        )
        self.assertAlmostEqual(row["observed"], -0.72576, places=4)
        self.assertAlmostEqual(row["pulse"], -0.70586, places=4)

    def test_middle_gate_keeps_time_at_each_physical_read(self):
        from dataclasses import replace
        from gravity.tungsten_phase import apparatus

        setup = replace(apparatus.NOMINAL, pulse_spacing=1.0, half_middle_gap=0.35)
        grid = apparatus.prefix_times(setup, 4)
        self.assertEqual(len(grid), 32)
        total = 0.0
        for i in range(8):
            cell = grid[4 * i : 4 * i + 4]
            self.assertTrue(all(i / 4 <= t <= (i + 1) / 4 for t, w in cell))
            self.assertTrue(all(w == 0 or abs(t - 1.0) >= 0.35 for t, w in cell))
            total += sum(t * w for t, w in cell)
            right = (i + 1) / 4
            expected = min(right, 0.65) ** 2 / 2 + max(0.0, right**2 - 1.35**2) / 2
            self.assertAlmostEqual(total, expected)
        self.assertEqual(
            apparatus.prefix_times(apparatus.NOMINAL, 8),
            apparatus.times(apparatus.NOMINAL, 8),
        )

    def test_one_phase_sets_transfer_and_source_recoil(self):
        slow, fast = b.pulse((1 + 0j, 0j), math.pi / 2, math.pi / 2)
        self.assertAlmostEqual(abs(slow) ** 2 + abs(fast) ** 2, 1.0)
        self.assertAlmostEqual(fast.real, 2**-0.5)
        self.assertAlmostEqual(fast.imag, 0.0)
        self.assertAlmostEqual(b.recoil_change((1.0, 0.0), (slow, fast)), 1.0)
        self.assertAlmostEqual(
            b.recoil_change((0.0, 1.0), b.pulse((0.0, 1.0), math.pi, 0.0)), -2.0
        )

    def test_signed_phase_step_at_a_real_pulse_and_both_free_intervals(self):
        for t, expected in (
            (-6000.0, 0.0),
            (-5000.0, -(2**-0.5)),
            (-100.0, -1.0),
            (0.0, 0.0),
            (100.0, 1.0),
            (6000.0, 0.0),
        ):
            self.assertAlmostEqual(b.phase_step(t, 1e-5), expected, places=5)

    def test_time_of_every_braking_transfer_counts(self):
        dt = 0.003
        read = 27 * dt
        times = [(i + 0.5) * dt for i in range(27)]
        for stagger in (0.0, dt / 4):
            position, speed = b.braking(
                0.24, read, [t - stagger for t in times], [t + stagger for t in times]
            )
            self.assertAlmostEqual(position, 0.24 + 56 * phase.RECOIL * read)
            self.assertAlmostEqual(speed, 2 * phase.RECOIL)
        with self.assertRaises(ValueError):
            b.braking(0.24, read, times[:-1], times)

    def test_resolved_mirror_recombines_arms_and_recovers_nominal_triangle(self):
        for order in (4, 52):
            for gap in (0.0, 0.001, 0.003):
                kicks = b.sequence(order, gap)
                self.assertEqual(sum(u - l for _, u, l in kicks), 0)
                self.assertAlmostEqual(
                    sum((u - l) * (2 * phase.T - t) for t, u, l in kicks), 0.0
                )
            for t in (0.0, 0.41, phase.T, 1.14, 2 * phase.T):
                up, lo = b.displacements(b.sequence(order, 0.0), t)
                self.assertAlmostEqual(
                    up - lo, order * phase.RECOIL * min(t, 2 * phase.T - t)
                )
