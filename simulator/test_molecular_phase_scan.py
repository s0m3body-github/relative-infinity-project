from fractions import Fraction as F
import math
import unittest

from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan import (
    acquisition,
    scans,
)


class MolecularPhaseScan(unittest.TestCase):
    def test_symmetric_estimates_for_both_harmonics(self):
        for order, expected in ((1, -1), (2, 1)):
            # Input is cos(2*phase) in degrees.
            y = {60: F(-1, 2), -60: F(-1, 2), 90: -1, -90: -1, 180: 1}
            self.assertEqual(acquisition.combine(y, order), expected)
        for k in (0, 1, 2):
            for fn in (math.cos, math.sin):
                vals = {d: fn(k * math.radians(d)) for d in acquisition.PHASES}
                self.assertAlmostEqual(acquisition.combine(vals, 2), fn(0))

    def test_five_off_target_phases_cannot_exclude_third_harmonic(self):
        def unseen(x):
            return (x + 1) * x * (x - F(1, 2))

        self.assertEqual([unseen(x) for x in (-1, 0, F(1, 2))], [0, 0, 0])
        self.assertEqual(unseen(1), 1)
        # 0 <= (1/2 +/- h/8) <= 1 on [-1,1] by |h| <= 2*1*1.5.
        self.assertLess(F(3, 8), F(1, 2))

    def test_independent_parity_of_general_state(self):
        # A classical antiparallel spin mixture gives a constant term after a quarter turn.
        # Equatorial correlation tensor gives offset and both second quadratures.
        for t in (0.0, 0.234, 0.9, 2.45):
            c, s = math.cos(t), math.sin(t)
            v = 0.7 * c * c - 0.4 * s * s + 0.5 * c * s
            self.assertAlmostEqual(
                v, 0.15 + 0.55 * math.cos(2 * t) + 0.25 * math.sin(2 * t)
            )
        a = [-1.13, 1.42, 3.04]
        y = [math.sin(2 * t) + 0.03 for t in a]
        self.assertAlmostEqual(scans.interpolate(a, y, 0.41, 2), math.sin(0.82) + 0.03)
        self.assertGreater(
            abs(scans.interpolate(a, y, 0.41, 1) - math.sin(0.82) - 0.03), 0.2
        )

    def test_mirror_schedule_removes_linear_drift(self):
        plan = acquisition.schedule()
        self.assertEqual(len(plan), 20)
        for route in ("A", "B"):
            for phase in acquisition.PHASES:
                times = [i for i, pair in enumerate(plan) if pair == (route, phase)]
                self.assertEqual(len(times), 2)
                self.assertEqual(sum(times), len(plan) - 1)

    def test_blind_block_sign_and_thermal_reference(self):
        from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan import (
            assay,
        )

        def rows(ref_a):
            return [
                dict(
                    block="one",
                    slot=i + 1,
                    route=r,
                    phase_deg=d,
                    echo=(2 if r == "A" else 1) + i - 9.5,
                    thermal01=1,
                    thermal12=ref_a,
                )
                for i, (r, d) in enumerate(acquisition.schedule())
            ]

        vals = assay.block(rows(1), divisor=1)
        self.assertAlmostEqual(vals["primary_gap"], 1.166)
        self.assertAlmostEqual(vals["second_order_gap"], 1.166)
        self.assertGreater(assay.block(rows(2), divisor=1)["primary_gap"], 0)
        self.assertLess(assay.block(rows(3), divisor=1)["primary_gap"], 0)
        self.assertAlmostEqual(vals["A_even_check"], 0)
        self.assertAlmostEqual(vals["B_odd_check"], 0)
        with self.assertRaises(ValueError):
            assay.block(rows(1)[:-1], divisor=1)

    def test_archived_scans_retain_gaps_and_phase_holdouts(self):
        from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan.comparison import (
            score_sets,
        )

        counts = scans.counts()
        self.assertEqual(len(counts), 190)
        self.assertEqual(sum(r["n"] for r in counts), 590)
        self.assertLess(max(abs(r["prediction_minus_standard"]) for r in counts), 1e-8)
        bad = [
            r
            for r in score_sets(
                counts,
                "scan",
                lambda r: abs(r["phase_pi"]) < 1 / 3,
                "prediction",
                "constant",
            )
            if not r["passes"]
        ]
        self.assertEqual(len(set(r["run"] for r in bad)), 3)
        for panel in "ef":
            rows = scans.parity(panel)
            self.assertTrue(all(not r["central"] for r in rows if r["role"] != "held"))
            self.assertEqual(sum(r["role"] == "control3" for r in rows), 3)
            self.assertEqual(sum(r["role"] == "extra2" for r in rows), 2)

    def test_signed_complex_calibration_and_denominator_resolution(self):
        from foundations.local_dynamics.motion_phase.molecular_qutrit.phase_scan.receiver import (
            relative,
        )

        # The true normalized science signal is (1/3, -1/2).
        for g in [(5, 0), (-2, 3), (0, -1)]:

            def read(z):
                return (
                    F(8) + g[0] * z[0] - g[1] * z[1],
                    F(-7) + g[0] * z[1] + g[1] * z[0],
                )

            vals = [read(v) for v in [(F(1, 3), F(-1, 2)), (1, 0), (0, 0)]]
            self.assertEqual(relative(*vals), (F(1, 3), 0))
            v, e = relative(*vals, (F(1, 100),) * 3)
            shifted = (vals[0][0] + F(1, 100), vals[0][1])
            self.assertLessEqual(abs(relative(shifted, *vals[1:])[0] - v), e)
        self.assertEqual(relative((1, 0), (1, 0), (0, 0), (0, 0, F(1, 10))), (1, 0))
        with self.assertRaises(ValueError):
            relative((1, 0), (1, 0), (0, 0), (0, 1, 0))
