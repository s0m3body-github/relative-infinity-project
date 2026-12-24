"""Predictions from conserved load and masked coherent contacts on radial shells."""

import csv
import json
from fractions import Fraction as F
from math import comb
from pathlib import Path
from unittest import TestCase


class ShellExchangeTests(TestCase):
    def test_local_preparation_and_reversible_history_on_every_small_ring(self):
        from itertools import combinations

        from gravity.spherical_collapse.exchange import ordering

        for m in range(1, 6):
            for busy in combinations(range(2 * m), m):
                initial = tuple(int(i in busy) for i in range(2 * m))
                state = initial
                history = []
                for _ in range(m - 1):
                    state, moves = ordering.step(state)
                    history.append(moves)
                self.assertTrue(all(x != state[i - 1] for i, x in enumerate(state)))
                for moves in reversed(history):
                    state = ordering.undo(state, moves)
                self.assertEqual(state, initial)
            self.assertEqual(
                ordering.history_bits(2 * m), (comb(2 * m, m) // 2 - 1).bit_length()
            )

    def test_exchange_energy_and_fixed_capacity_allow_the_grouped_ring(self):
        from gravity.spherical_collapse.exchange import contacts as c
        from gravity.spherical_collapse.exchange import ordering

        f = F(3, 5)
        self.assertEqual(ordering.uniform_trial_energy(c.ALTERNATING, f), -2 * f)
        self.assertLess(ordering.uniform_trial_energy(c.GROUPED, f), -2 * f)

    def test_constant_source_flux_and_measured_geometric_mass(self):
        from gravity.spherical_collapse.exchange import contacts as c

        self.assertTrue(c.geometric_mass(F(8, 5), c.ALTERNATING).contains(1))
        self.assertGreater(c.geometric_mass(F(8, 5), c.GROUPED).low, 1)

    def test_autonomous_band_velocity_from_the_finite_transfer_matrix(self):
        from gravity.spherical_collapse.exchange import bands
        from gravity.spherical_collapse.exchange import contacts as c

        f = F(3, 5)
        for cycle, target in (
            (c.ALTERNATING * 4, f),
            (c.DOUBLE * 4, f * f),
            (c.GROUPED, None),
        ):
            exact = bands.speed(cycle, f)
            if target:
                self.assertTrue(exact.contains(target))
            for q in (F(1, 100), F(1, 1000)):
                measured = bands.secant(cycle, f, q)
                self.assertLess(
                    max(abs(exact.low - measured.high), abs(exact.high - measured.low)),
                    q * q,
                )
        grouped = bands.area_radius_infimum(c.GROUPED)
        self.assertTrue(F(155, 100) < grouped.low < grouped.high < F(8, 5))

    def test_autonomous_pulse_crosses_a_spatially_varying_radial_load(self):
        from gravity.spherical_collapse.exchange import bands

        coarse, bc = bands.radial_phase_check(32, F(2))
        fine, bf = bands.radial_phase_check(128, F(2))
        self.assertTrue(0 < fine < coarse < bc)
        self.assertTrue(fine < bf < bc)

    def test_collective_contact_against_all_nine_higher_occupation_markers(self):
        from simulator.evidence import evaluate

        (record,) = evaluate(case="collective-qubit-coupling")
        points = record["comparison"]["points"]
        self.assertEqual(len(points), 9)
        self.assertTrue(all(p["observed_se"] is None for p in points))
        self.assertLess(record["comparison"]["hajduch_rmse"], 2)
        self.assertTrue(all(abs(p["hajduch_minus_standard"]) < 1e-10 for p in points))

    def test_mercury_forecasts_against_shared_dated_roundtrip_measurements(self):
        project = Path(__file__).resolve().parents[1]
        results = project / "gravity/spherical_collapse/exchange/results"
        summary = json.loads((results / "mercury_summary.json").read_text())
        summed_squares = {"both_gated": 0.0, "both_fixed": 0.0, "gr": 0.0}
        held_out = 0
        scale = F(299792458, 2)
        with (
            (project / "gravity/orbits/mercury/results/ranges.csv").open() as reference,
            (results / "mercury.csv").open() as alternatives,
        ):
            for measured, new in zip(
                csv.DictReader(reference), csv.DictReader(alternatives), strict=True
            ):
                for key in ("utc", "transmit", "receive", "split"):
                    self.assertEqual(measured[key], new[key])
                observed = F(measured["observed_roundtrip_s"])
                gr = F(measured["gr_roundtrip_s"])
                self.assertEqual(gr, F(measured["hajduch_roundtrip_s"]))
                forecast = measured["split"] == "forecast"
                if forecast:
                    held_out += 1
                    summed_squares["gr"] += float(scale * (gr - observed)) ** 2
                for name in ("both_gated", "both_fixed"):
                    prediction = F(new[name + "_roundtrip_s"])
                    residual = scale * (prediction - observed)
                    for column, expected in (
                        ("_minus_observed_m", residual),
                        ("_minus_gr_m", scale * (prediction - gr)),
                    ):
                        self.assertLess(
                            abs(F(new[name + column]) - expected), F(3, 10_000)
                        )
                    if forecast:
                        summed_squares[name] += float(residual) ** 2
        self.assertEqual(held_out, 220)
        for name, value in summed_squares.items():
            self.assertAlmostEqual(
                (value / held_out) ** 0.5, summary[name]["test"]["rms_m"], delta=0.0003
            )
        for name in ("alternating", "grouped"):
            self.assertEqual(summary[name]["test"], summary["gr"]["test"])

    def test_area_reciprocity_and_one_cycle_of_individual_load_swaps(self):
        from gravity.spherical_collapse.exchange import contacts as c

        self.assertEqual(list(c.port_counts(5)), [2, 6, 12, 20, 30])
        loads = c.vacuum_loads(2, 6, F(1))
        self.assertEqual(loads, [F(1, j) for j in range(2, 7)])
        self.assertEqual(c.swap_cycle(3, 60, F(1)), (60, 60))
        self.assertEqual(c.swap_cycle(4, 60, F(1)), (60, 60))

    def test_load_builds_up_only_from_neighbours_and_the_measured_source(self):
        from gravity.spherical_collapse.exchange import contacts as c

        p = [F(0)] * 7
        steady = c.vacuum_loads(3, 9, 2)
        self.assertEqual(c.load_step(3, steady, 2), steady)
        for i in range(256):
            p = c.load_step(3, p, 2)
            if i < 6:
                self.assertEqual(p[-1], 0)
        self.assertTrue(
            all(0 <= s - x < F(1, 30) for s, x in zip(steady, p, strict=True))
        )

    def test_two_independently_permutable_faces_give_a_product(self):
        from gravity.spherical_collapse.exchange import contacts as c

        for nx, ny in ((0, 3), (1, 4), (3, 2), (4, 4)):
            self.assertEqual(
                c.squared_collective_rate(
                    [1] * nx + [0] * (4 - nx), [1] * ny + [0] * (4 - ny)
                ),
                F(nx * ny, 16),
            )
        self.assertEqual(c.edge_histogram(c.ALTERNATING), (0, 1, 0))
        self.assertEqual(c.edge_histogram(c.GROUPED), (F(1, 8), F(3, 4), F(1, 8)))
        self.assertEqual(c.ppn(c.GROUPED), c.ppn(c.ALTERNATING))
        self.assertEqual(c.ppn(c.DOUBLE), (0, 1))

    def test_first_arrival_order_on_the_finite_network(self):
        from gravity.spherical_collapse.exchange import contacts as c
        from gravity.spherical_collapse.exchange import rays

        box = rays.finite_record(c.ALTERNATING, 4000).crossing
        self.assertTrue(box.low <= F("1.54706035") <= box.high)
        self.assertLess(box.high - box.low, F(1, 1000))
        clock = rays.finite_record(c.ALTERNATING, 1000).echo
        self.assertTrue(1383 < clock.low <= clock.high < 1384)

    def test_clock_and_ruler_must_be_read_from_the_same_contacts(self):
        from gravity.spherical_collapse.exchange import contacts as c
        from gravity.spherical_collapse.exchange import rays
        from gravity.spherical_collapse.exterior import diamonds, radar

        native, other = (
            rays.limiting_record(cycle, 32) for cycle in (c.ALTERNATING, c.GROUPED)
        )
        ref = diamonds.fourth_radius(1, F(31, 20), F(3, 2), F(8, 5))
        self.assertTrue(native.crossing.overlaps(ref))
        self.assertTrue(native.echo.overlaps(radar.reference_ticks("smooth")))
        self.assertLess(native.crossing.high - native.crossing.low, F(1, 10**7))
        self.assertFalse(other.crossing.overlaps(native.crossing))
        self.assertFalse(other.echo.overlaps(native.echo))
        self.assertTrue(F(3, 2) < other.crossing.low < F(8, 5))
        with self.assertRaises(ValueError):
            rays.limiting_record(c.DOUBLE, 32)

    def test_shadow_with_continuously_active_grouped_contacts(self):
        from gravity.spherical_collapse.exchange import bands, shadow
        from gravity.spherical_collapse.exchange import contacts as c

        prepared = bands.critical_curve(c.ALTERNATING)
        timed = shadow.critical_curve(c.ALTERNATING)
        self.assertTrue(
            all(a.overlaps(b) for a, b in zip(prepared, timed, strict=True))
        )
        label, area, impact, delta = bands.critical_curve(c.GROUPED)
        self.assertTrue(F("1.66") < label.low <= label.high < F("1.67"))
        self.assertTrue(F("1.80") < area.low <= area.high < F("1.81"))
        self.assertTrue(F("0.0965") < delta.low <= delta.high < F("0.0966"))
        for r in (F("1.65"), F("1.69")):
            squared = (r * r + F(3, 16) * r / (r - 1)) * r / (r - 1)
            self.assertLess((impact * impact).high, squared)

    def test_strong_field_critical_curve_on_the_two_mass_priors(self):
        from gravity.spherical_collapse.exchange import contacts as c
        from gravity.spherical_collapse.exchange import shadow
        from simulator.evidence import evaluate

        _, r0, b0, d0 = shadow.critical_curve(c.ALTERNATING)
        self.assertTrue(r0.contains(F(3, 2)))
        self.assertTrue((b0 * b0).contains(F(27, 4)))
        self.assertTrue(d0.contains(0))
        delta = shadow.critical_curve(c.GROUPED)[-1]
        self.assertTrue(F(3, 100) < delta.low <= delta.high < F(5, 100))
        (result,) = evaluate(case="sgr-a-shadow-size")
        self.assertEqual(len(result["comparison"]["points"]), 2)
        self.assertEqual(
            [p["observed"] for p in result["comparison"]["points"]], [-0.08, -0.04]
        )
        self.assertTrue(
            all("credible68_high" in p for p in result["comparison"]["points"])
        )
        vlti = shadow.max_same_pair_weight(F(1, 100))
        keck = shadow.max_same_pair_weight(F(5, 100))
        self.assertTrue(vlti.high < F(1, 8) < keck.low)
