import math
import unittest
from copy import deepcopy

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response import experiment
from quantum.electron_current.collision_light.response.channel_transfer import transfer


class CollisionTransfer(unittest.TestCase):
    def test_published_phase_diagnostic_preserves_flux_and_other_energies(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            measurements,
            phases,
        )

        run = measurements.model_run(profile="orbital")
        for scheme in ("70", "80"):
            result, errors = phases.replace(run, scheme, "both", 4)
            self.assertEqual(len(errors), 18)
            self.assertIs(result["partials"]["54.0"], run["partials"]["54.0"])
            for j in range(5):
                old = run["partials"]["54.4"][str(j)]["columns"]
                new = result["partials"]["54.4"][str(j)]["columns"]
                for a, b in zip(old, new, strict=True):
                    if a[0] != 2:
                        self.assertEqual(a, b)
                    for spin in (2, 3):
                        self.assertAlmostEqual(
                            abs(complex(*a[spin])), abs(complex(*b[spin]))
                        )
            row = phases.reading(result, errors, 30)
            self.assertLess(row["real_interval"][0], row["real"])
            self.assertGreater(row["real_interval"][1], row["real"])

    def test_published_direction_only_moves_probability_within_2p(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            measurements,
            phases,
        )

        run = measurements.model_run(profile="orbital")
        for scheme in ("70", "80"):
            result, errors = phases.replace(run, scheme, "direction", 4)
            self.assertEqual(len(errors), 18)
            for j in range(5):
                for spin in (2, 3):

                    def norm(r):
                        return sum(
                            abs(complex(*c[spin])) ** 2
                            for c in r["partials"]["54.4"][str(j)]["columns"]
                            if c[0] == 2
                        )

                    self.assertAlmostEqual(norm(result), norm(run))

    def test_full_low_published_2p_amplitude_in_scattered_wave_units(self):
        from math import pi, sqrt
        from quantum.electron_current.collision_light.response.channel_transfer import (
            measurements,
            phases,
        )

        run = measurements.model_run(profile="orbital")
        res, _ = phases.replace(run, "80", "full", 4)
        c = next(c for c in res["partials"]["54.4"]["0"]["columns"] if c[0] == 2)
        k = sqrt(2 * 54.4 / readout.HARTREE_EV)
        levels = run["target"]["energies"]
        kf = sqrt(k * k + 2 * (levels[0] - levels[2]))
        self.assertAlmostEqual(
            complex(*c[2]), -2j * pi * sqrt(k * kf) * complex(0.00935, 0.0147)
        )

    def test_return_is_reversible_and_conserves_both_ports(self):
        b, u = transfer.rotate(0.35, 0.2, 0.31)
        self.assertAlmostEqual(b * b + u * u, 0.35**2 + 0.2**2)
        back = transfer.rotate(b, u, -0.31)
        self.assertAlmostEqual(back[0], 0.35)
        self.assertAlmostEqual(back[1], 0.2)

    def test_zero_return_and_finite_amplitude_interference(self):
        run = readout.archive(experiment.COLUMNS / "target34.json")
        for energy, angle in ((54, 100), (100, 5), (200, 125)):
            curve = transfer.curve(run, energy, angle, "excitation")
            for alpha in (0, 0.13, -0.07):
                rotated = transfer.transform(run, {energy: alpha})
                p = readout.intensities(rotated, energy, angle)
                self.assertAlmostEqual(curve.value(alpha), p["excitation"], places=11)
                self.assertEqual(
                    p["elastic"], readout.intensities(run, energy, angle)["elastic"]
                )

    def test_two_independent_calibration_anchors_and_extrapolation(self):
        self.assertAlmostEqual(transfer.angle_at(0.04, 0.08, 100), 0.04)
        self.assertAlmostEqual(transfer.angle_at(0.04, 0.08, 54.4), 0.08)
        self.assertLess(transfer.angle_at(0.04, 0.08, 200), 0.04)
        cal = transfer.calibrate()
        self.assertAlmostEqual(
            cal["mixture"].value(cal["alpha100"][1]), cal["count100"][1]
        )
        self.assertAlmostEqual(cal["photon"].value(cal["alpha54"][1]), 7.54)
        for anchors in (cal["alpha100"], cal["alpha54"]):
            self.assertLess(anchors[0], anchors[1])
            self.assertLess(anchors[1], anchors[2])

    def test_solid_angle_calibration_weights(self):
        angles = [5, 10, 25]
        w = transfer.strip_weights(angles)
        self.assertEqual(len(w), 3)
        cap = 2 * math.pi * (math.cos(math.radians(5)) - math.cos(math.radians(25)))
        self.assertAlmostEqual(sum(w), cap)
        with self.assertRaises(ValueError):
            transfer.strip_weights([5, 5])

    def test_compact_contact_calibration_and_finite_spatial_sum(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            compact,
        )

        fit = compact.fit()
        self.assertAlmostEqual(fit.angle(100), fit.alpha100)
        self.assertAlmostEqual(fit.angle(54.4), fit.alpha54)
        self.assertGreater(fit.radius, 0)
        for x in (0, 0.0001, 0.5, 2, 4, 6):
            estimate, error = compact.finite_overlap(x, 128)
            self.assertLessEqual(abs(estimate - compact.overlap(x)), error + 2e-15)
        self.assertAlmostEqual(compact.overlap(0), 1)

    def test_compact_branch_boundaries(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            compact,
        )

        for a, b in ((0, 0.09), (0.05, 0.05)):
            model = compact.from_anchors(a, b)
            self.assertAlmostEqual(model.angle(54.4), b)
            self.assertAlmostEqual(model.angle(100), a)
        for a, b in ((-0.01, 0.09), (0.12, 0.09)):
            with self.assertRaises(ValueError):
                compact.from_anchors(a, b)

    def test_existing_charge_density_needs_only_the_100_ev_input(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            compact,
        )

        run = readout.archive(transfer.TARGET)
        alpha = 0.02
        self.assertAlmostEqual(compact.charge_angle(run, alpha, 100), alpha)
        self.assertAlmostEqual(compact.charge_overlap(run, 0), 1)
        self.assertEqual(compact.charge_angle(run, 0, 54.4), 0)

    def test_wavefunction_contact_uses_the_original_finite_region(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            compact,
        )

        radius = readout.archive(transfer.TARGET)["settings"]["inner"]
        tail = math.exp(-radius) * (1 + radius + radius**2 / 2)
        for k in (0, 0.00001, 1, 2, 4):
            exact = compact.orbital_overlap(k, radius)
            self.assertLessEqual(abs(exact - 1 / (1 + k * k) ** 2), 2 * tail + 2e-15)
            sample, error = compact.orbital_cells(k, radius, 512)
            self.assertLessEqual(abs(exact - sample), error + 2e-15)
        self.assertNotEqual(
            compact.orbital_overlap(2, 3), compact.orbital_overlap(2, 28)
        )

    def test_scored_repair_has_identical_absolute_measurement_and_one_calibration(self):
        from simulator import parity
        from simulator.evidence import evaluate

        (old,) = evaluate(case="hydrogen-calibrated-excitation-angle")
        (new,) = evaluate(case="hydrogen-charge-return-excitation")
        self.assertTrue(parity.same_measurement(old, new))
        for key in ("method", "optical_density_setting", "observations"):
            altered = deepcopy(new)
            altered["excitation_calibration"][key] = None
            self.assertFalse(parity.same_measurement(old, altered))
        altered = deepcopy(new)
        altered["excitation_calibration"]["photon_anchor"] = 7.54
        self.assertFalse(parity.same_measurement(old, altered))
        altered["excitation_calibration"] = old["excitation_calibration"]
        self.assertFalse(parity.same_measurement(old, altered))
        self.assertEqual(len(new["comparison"]["points"]), 37)
        self.assertTrue(all(h for _, h, s in parity.decisions(new) if s))

    def test_one_orbital_law_keeps_the_adverse_photon_and_calibration(self):
        from simulator.evidence import evaluate
        from simulator import parity

        (total,) = evaluate(case="hydrogen-orbital-return-excitation")
        self.assertEqual(sum(s and h for _, h, s in parity.decisions(total)), 24)
        p20 = next(
            p for p in total["return_envelopes"] if p["setting"] == "54 eV, 20 deg"
        )
        self.assertLess(p20["pixels"][0], 0.900)
        self.assertGreater(p20["pixels"][1], 0.900)
        (ratios,) = evaluate(case="hydrogen-orbital-return-ratio")
        self.assertEqual(ratios["metrics"]["within"], 6)
        self.assertEqual(sum(r["bars_inside"] for r in ratios["return_envelopes"]), 3)
        (split,) = evaluate(case="hydrogen-orbital-return-orbitals")
        self.assertEqual(split["metrics"]["within"], 33)
        (photon,) = evaluate(case="hydrogen-orbital-return-correlation")
        self.assertEqual(
            [k for k, h, s in parity.decisions(photon) if s and not h], ["30 deg, real"]
        )

    def test_one_rotation_cannot_cover_two_reference_passing_readings(self):
        from quantum.electron_current.collision_light.response.channel_transfer import (
            certificate,
        )

        proof = certificate.exclusion()
        self.assertEqual(len(proof["charts"]), 2)
        self.assertTrue(all(row["excluded_intervals"] > 0 for row in proof["charts"]))
        self.assertLess(
            proof["near_zero_maximum_for_photon"], proof["near_zero_minimum_for_2p"]
        )
