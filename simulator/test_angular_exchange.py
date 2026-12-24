import unittest
from math import cos, sin

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.channel_transfer import (
    compact,
    transfer,
)
from quantum.electron_current.collision_light.response.angular_exchange import exchange


class AngularExchange(unittest.TestCase):
    def test_primary_table_widths_and_misprints_are_explicit(self):
        from quantum.electron_current.collision_light.response.angular_exchange import (
            primary,
        )

        photon = primary.report("photon")
        pp = {p["setting"]: p for p in photon["comparison"]["points"]}
        self.assertEqual(len(pp), 14)
        self.assertEqual(pp["70 deg, lam"]["observed"], 0.816)
        self.assertEqual(pp["30 deg, real"]["observed_se"], 0.0105)
        self.assertEqual(pp["70 deg, real"]["observed_se"], 0.00105)
        counts = primary.report("orbitals")
        pc = {p["setting"]: p for p in counts["comparison"]["points"]}
        self.assertEqual(len(pc), 33)
        self.assertEqual(pc["120 deg, 2s method 2"]["observed"], 0.321)
        self.assertEqual(pc["120 deg, 2s method 2"]["later_observed"], 0.00321)
        self.assertEqual(pc["10 deg, 2s method 1"]["observed_se"], 0.640)
        self.assertEqual(len(primary.report("summed")["comparison"]["points"]), 11)
        from quantum.electron_current.collision_light.response.angular_exchange import (
            diagnostics,
        )

        cut = diagnostics.reference_passing_conflict()
        self.assertLess(cut["alpha100_max_50_widest"], cut["alpha100_min_54_sum"])
        self.assertTrue(cut["standard_inside_even_with_trace_and_pixel_shifts"])
        self.assertTrue(cut["standard_inside_printed_54_band"])

    def test_return_proportional_to_unobserved_flux_preserves_normalization(self):
        from quantum.electron_current.collision_light.response.angular_exchange import (
            diagnostics,
            heldout,
        )

        primary = readout.archive(transfer.TARGET)
        reserve = readout.archive(heldout.TARGET)
        s50 = diagnostics.unobserved_cross_section(reserve, 50)
        s54 = diagnostics.unobserved_cross_section(primary, 54.4)
        self.assertAlmostEqual(s50, 3.060379, places=5)
        self.assertAlmostEqual(s54, 3.073242, places=5)
        self.assertGreater(
            s50 / s54,
            diagnostics.energy_conflict()["largest_nonnegative_energy_ratio_widest"],
        )

    def test_graph_errors_calibration_and_reference_trace(self):
        from simulator import parity
        from quantum.electron_current.collision_light.response.angular_exchange import (
            heldout,
        )
        from quantum.electron_current.collision_light.response.channel_transfer import (
            measurements,
        )

        report = heldout.report()
        self.assertEqual(
            report["excitation_calibration"], measurements.training_record()
        )
        data = list(heldout.observations())
        self.assertEqual(len({p["angle_deg"] for p in data}), 28)
        for r in data:
            self.assertLess(r["lower"], r["observed"])
            self.assertLess(r["observed"], r["upper"])
            self.assertLess(r["standard_interval"][0], r["standard"])
            self.assertGreater(r["standard_interval"][1], r["standard"])
        p = report["comparison"]["points"]
        self.assertEqual(sum(r["hajduch_miss_for_all_pixel_picks"] for r in p), 11)
        self.assertEqual(
            sum(r["standard_pass_for_all_pixel_and_trace_picks"] for r in p), 24
        )
        old = parity.fingerprint(report)
        p[0]["observed_upper"] *= 1.001
        self.assertNotEqual(parity.fingerprint(report), old)

    def test_clock_refinement_is_smaller_than_photon_margin_at_frozen_strength(self):
        from quantum.electron_current.collision_light.response.angular_exchange import (
            diagnostics,
        )

        at30 = diagnostics.timing_bounds()[1]
        lo, hi = at30["real_interval"]
        self.assertLess(lo, at30["real"])
        self.assertGreater(hi, at30["real"])
        self.assertLess(hi, 0.223)
        self.assertLess(hi - lo, 1e-6)
        self.assertEqual(exchange.timing_error(0, 32), 1 / 32)

    def test_reserved_energy_and_incompatible_transfer_strengths(self):
        from quantum.electron_current.collision_light.response.angular_exchange import (
            diagnostics,
            heldout,
        )

        comparison = heldout.report()
        self.assertEqual(
            (
                comparison["metrics"]["within"],
                comparison["standard"]["metrics"]["within"],
            ),
            (12, 28),
        )
        p = next(
            p
            for p in comparison["comparison"]["points"]
            if p["setting"] == "50 eV, 107 deg"
        )
        self.assertTrue(p["hajduch_miss_for_all_pixel_picks"])
        self.assertGreater(p["signed_hajduch_bars"], 4)
        cut = diagnostics.energy_conflict()
        self.assertLess(cut["alpha100_max_50_widest"], cut["alpha100_min_54p"])
        self.assertGreater(min(cut["derivative_lower_bounds"]), 0)
        self.assertLess(cut["largest_nonnegative_energy_ratio_widest"], 0.51)

    def test_corrected_photon_success_retains_all_prior_reference_controls(self):
        from simulator import parity
        from quantum.electron_current.collision_light.response.angular_exchange import (
            measurements,
        )
        from quantum.electron_current.collision_light.response.channel_transfer import (
            measurements as earlier,
            study,
        )

        m = exchange.model(transfer.TARGET, "outside")
        audit = study.audit(m, transfer.TARGET)
        for item in audit.values():
            if isinstance(item, dict) and "reference_only" in item:
                self.assertEqual(item["reference_only"], [])
        self.assertEqual(audit["orbitals"]["within"], 33)
        old, new = earlier.photon(), measurements.report("correlation")
        self.assertTrue(parity.same_measurement(old, new))

        def accepted(report):
            return {
                p["setting"]
                for p in report["comparison"]["points"]
                if abs(p["hajduch_minus_observed"]) <= 2 * p["observed_se"]
            }

        self.assertEqual(accepted(old) - accepted(new), set())
        self.assertEqual(
            accepted(new) - accepted(old), {"30 deg, real", "120 deg, real"}
        )
        for before, after in (
            (
                earlier.collision("excitation", "orbital"),
                measurements.report("excitation"),
            ),
            (earlier.resolved("orbital"), measurements.report("orbitals")),
        ):
            self.assertEqual(accepted(before), accepted(after))
        new["criterion"] = "Changed score"
        self.assertFalse(parity.same_measurement(old, new))

    def test_two_contact_times_and_refinement(self):
        elastic = 0.4 + 0.3j
        for n in (1, 2, 7, 32):
            for kind in ("outside", "inside"):
                expected = sum(
                    elastic
                    ** (1 - abs(i - j) / n if kind == "outside" else abs(i - j) / n)
                    for i in range(n)
                    for j in range(n)
                ) / (n * n)
                self.assertAlmostEqual(
                    exchange.contact_factor(elastic, kind, n), expected
                )
                self.assertLessEqual(abs(expected), 1)
        for kind in ("outside", "inside"):
            for s in (1, 0.2 + 0.7j, -0.65 + 0.05j, 0.0001):
                fine = exchange.contact_factor(s, kind, 1024)
                coarse = exchange.contact_factor(s, kind, 32)
                self.assertLessEqual(
                    abs(fine - coarse),
                    exchange.timing_error(s, 32)
                    + exchange.timing_error(s, 1024)
                    + 1e-14,
                )
            self.assertEqual(exchange.contact_factor(1, kind, 16), 1)
        self.assertAlmostEqual(exchange.contact_factor(0, "inside", 16), 1 / 16)
        self.assertEqual(exchange.contact_factor(0, "outside", 16), 0)

    def test_spectator_dilation_and_closed_triplet(self):
        elastic, u, b, alpha = 0.3 + 0.4j, 0.5, 0.25, 0.23
        coherent = exchange.spectator("elastic", elastic, 2)
        self.assertEqual(coherent, elastic)
        a = b * cos(alpha) + coherent * u * sin(alpha)
        other = coherent * u * cos(alpha) - b * sin(alpha)
        self.assertAlmostEqual(
            abs(a) ** 2 + abs(other) ** 2 + (1 - abs(elastic) ** 2) * u * u,
            b * b + u * u,
        )
        self.assertEqual(exchange.spectator("survival", elastic, 3), 0.5)
        self.assertEqual(exchange.spectator("pair", elastic, 3), 0)
        self.assertEqual(exchange.spectator("pair", elastic, 2), 1)

    def test_return_preserves_norm_and_orthogonal_amplitude(self):
        waves = [0.12 + 0.20j, -0.07j, 0.09 + 0.04j]
        first = [0.03j, -0.17j, 0.13j]
        alpha, u = 0.23, 0.4
        axis = exchange.port(waves, first, "direct")
        x, y = axis
        out = [
            b + (cos(alpha) - 1) * z + sin(alpha) * u * w
            for b, z, w in zip(waves, x, y)
        ]
        projection = sum(z.conjugate() * b for z, b in zip(y, waves))
        after = sum(z.conjugate() * b for z, b in zip(y, out))
        for b, c, w in zip(waves, out, y):
            self.assertAlmostEqual(b - projection * w, c - after * w)
        remaining = u * cos(alpha) - projection.real * sin(alpha)
        self.assertAlmostEqual(
            sum(abs(v) ** 2 for v in waves) + u * u,
            sum(abs(v) ** 2 for v in out) + remaining**2,
        )

    def test_return_uses_only_prepared_directions(self):
        waves = [0.2j, 0.3]
        for b, v, mode in (
            (waves, [0, 0], "direct"),
            (waves, waves, "repeat"),
            ([1, 0], [0, 1], "direct"),
        ):
            p, w = exchange.port(b, v, mode)
            self.assertEqual(list(p), [0, 0])
            self.assertEqual(list(w), [0, 0])

    def test_total_direction_replays_previous_return(self):
        run = readout.archive(transfer.TARGET)
        angles = {
            e: compact.orbital_angle(run, 0.008, e) for e in map(float, run["partials"])
        }
        actual = exchange.transform(run, angles, "total")
        old = transfer.transform(run, angles)
        for e, a in ((54, 20), (54.4, 30), (100, 60), (200, 30)):
            p, q = (readout.intensities(r, e, a) for r in (actual, old))
            for key in ("elastic", "two_p", "ratio", "real"):
                self.assertAlmostEqual(p[key], q[key], places=11)
