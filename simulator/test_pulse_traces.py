"""Resolved reflected power, time alignment, and independent thermal mixture checks."""

import unittest
from math import pi
from statistics import mean
from unittest.mock import patch

from quantum.energy_exchange.drive_energy import finite, reference
from quantum.energy_exchange.drive_energy.analyse import acceptance_sensitivity
from quantum.energy_exchange.drive_energy.apparatus import CAL
from quantum.energy_exchange.drive_energy.traces import analyse, mixture_check, models


class PulseTraceTests(unittest.TestCase):
    def test_flux_integrals_recover_the_previous_three_energy_records(self):
        steps = 512
        dt = CAL.pulse_us / steps
        for angle in (0.4, 1.8, 2.6):
            incident = sum(
                CAL.omega((i + 0.5) * dt, angle * pi) ** 2 * dt / (4 * CAL.line_rate)
                for i in range(steps)
            )
            for solver, original, tol in (
                (models.finite_trace, finite.predict, 1e-9),
                (models.standard_trace, reference.predict, 2e-5),
            ):
                for rule in (CAL, acceptance_sensitivity()):
                    flux = solver(angle, steps, rule)
                    integral = [
                        mean(v[i] for v in flux) * CAL.pulse_us * 1000 - incident
                        for i in range(3)
                    ]
                    self.assertLess(
                        max(
                            abs(x - y)
                            for x, y in zip(integral, original(angle, steps, rule))
                        ),
                        tol,
                    )

    def test_calibration_uses_only_one_unconditioned_trace(self):
        data = {k: dict(v) for k, v in analyse.measurements().items()}
        for (fig, a, _), r in data.items():
            for label in r:
                if (fig, a, label) != ("S1", 1.0, "all"):
                    r[label] += 500
        base = analyse.timing_scan()
        with patch.object(analyse, "measurements", return_value=data):
            self.assertEqual(base, analyse.timing_scan.__wrapped__())

    def test_overlapping_panels_and_missing_outcomes(self):
        rows = analyse.rows()
        held = [r for r in rows if r["split"] == "holdout"]
        self.assertEqual(len({r["angle_pi"] for r in held}), 9)
        self.assertFalse(any(r["angle_pi"] == 1 for r in held))
        self.assertEqual(len(held), 639)
        self.assertEqual(sum(r["observable"] == "e_minus_g" for r in held), 318)
        self.assertEqual(
            len({(r["angle_pi"], r["time_ns"], r["observable"]) for r in held}), 639
        )

    def test_detector_changes_only_selected_records(self):
        for curve in (models.finite_trace, models.standard_trace):
            a = curve(1.8, 256, CAL)
            b = curve(1.8, 256, acceptance_sensitivity())
            self.assertEqual([v[0] for v in a], [v[0] for v in b])
            self.assertGreater(max(abs(v[2] - w[2]) for v, w in zip(a, b)), 0.0025)

    def test_independent_campaign_uses_convex_preparation_weights(self):
        self.assertLess(mixture_check.mixture_weight(), mixture_check.mixture_weight(8))
        self.assertGreater(mixture_check.mixture_weight(), 0.0)
        self.assertLess(mixture_check.mixture_weight(8), 1.0)
        self.assertEqual(len(mixture_check.comparison()), 14)
