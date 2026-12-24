import unittest


class SpectralTarget(unittest.TestCase):
    def test_jpl_polarizations_retain_the_analyzer_and_both_200_ev_widths(self):
        from copy import deepcopy
        from simulator import parity
        from quantum.electron_current.collision_light.response.prompt_light import later
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        old = later.report("ccc")
        new = m.registered("hydrogen-jpl-polarization-seeded-ccc")
        self.assertTrue(parity.same_measurement(old, new))
        pts = new["comparison"]["points"]
        self.assertEqual(
            [p["ccc_bracket"] for p in pts], [[35, 54.4], [100, 100], [200, 200]]
        )
        self.assertEqual(pts[2]["reported_width_range"], [0.005, 0.006])
        self.assertEqual([abs(p["finite_bars"]) <= 2 for p in pts], [True, True, False])
        self.assertEqual(
            [abs(p["reference_bars"]) <= 2 for p in pts], [True, True, False]
        )
        for field in (
            "material_calibration",
            "detector_calibration",
            "external_training",
            "comparison",
        ):
            altered = deepcopy(new)
            if field == "material_calibration":
                altered[field]["strength"] = 0
            elif field == "detector_calibration":
                altered[field]["prompt_directional_cascade"] = 0
            elif field == "external_training":
                altered[field][0]["upper"] += 0.1
            else:
                altered[field]["points"][2]["reported_width_range"] = [0.005, 0.005]
            self.assertFalse(parity.same_measurement(old, altered))

    def test_radius_comes_from_all_the_isolated_hydrogen_orbitals(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            atom,
        )

        self.assertEqual(atom.support(1e-4), 40)
        for n in (1, 2, 3):
            for l in range(n):
                self.assertAlmostEqual(atom.tail(n, l, 0), 1)
                self.assertLess(atom.tail(n, l, 36), 1e-4)
        self.assertGreater(atom.tail(3, 0, 34), 1e-4)
        self.assertAlmostEqual(atom.dipole_strength(2), 0.4161967179799827)
        self.assertAlmostEqual(atom.dipole_strength(3), 0.0791015625)

    def test_isolated_dipole_response_is_fixed_before_the_collision(self):
        from fractions import Fraction as F
        from quantum.electron_current.collision_light.response.spectral_target import (
            atom,
        )

        exact = atom.response_moments()
        self.assertEqual(
            exact,
            {"dipole_norm": F(3), "oscillator_sum": F(1), "polarizability": F(9, 2)},
        )
        self.assertAlmostEqual(
            sum(atom.dipole_strength(n) for n in (2, 3)), 0.4952982804799827
        )

    def test_reserved_low_energy_panel_keeps_the_two_forward_p_residuals(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )
        from quantum.electron_current.collision_light.response import mixture

        rows = m.rows(19.6, False)
        self.assertEqual(
            [sum(r["orbital"] == k for r in rows) for k in ("3s", "3p", "3d")],
            [2, 6, 5],
        )
        p = [r for r in rows if r["orbital"] == "3p" and r["angle_deg"] <= 20]
        for r in p:
            self.assertLess(mixture.signed_error(r["pecs_line_high"], r), -2)
            self.assertGreater(r["wang"], r["pecs"])
        twenty = p[1]
        self.assertLess(mixture.signed_error(twenty["ccc_line_low"], twenty), -2)
        self.assertGreater(mixture.signed_error(twenty["ccc_line_high"], twenty), -2)
        for r in rows:
            for side in ("low", "high"):
                self.assertLess(abs(mixture.signed_error(r["wang_line_" + side], r)), 2)
        self.assertEqual([r["orbital"] for r in m.rows(19.6, True)], ["3s", "3p", "3d"])

    def test_scalar_and_quadrupole_shapes_have_the_independent_static_responses(self):
        from fractions import Fraction as F
        from quantum.electron_current.collision_light.response.spectral_target import (
            atom,
        )

        self.assertEqual(
            atom.additional_static_responses(),
            {"scalar_r2": F(129, 2), "quadrupole": F(15)},
        )

    def test_partial_wave_totals_include_the_direct_tail_and_spin_weights(self):
        from math import pi
        from quantum.electron_current.collision_light.response.spectral_target import (
            waves,
        )

        direct = dict(ki=1, targets={"2": [0, 2]})
        proj = dict(born_totals={"2": pi + 0.125}, projected={"0": [[2, 0, 1.0, 0.0]]})
        blocks = {0: [(2, 0, [1.0j, 2.0j], 1.0)]}
        sums = waves.by_angular_momentum(direct, proj, blocks)["3s"]
        self.assertAlmostEqual(sums["partial_waves"][0], pi * (0.25 + 0.75 * 2))
        self.assertAlmostEqual(sums["unresolved_direct"], 0.125)

    def test_interval_composition_keeps_a_touching_edge(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            intervals,
        )

        self.assertEqual(
            intervals.intersection([[-1, -0.5], [0, 0.2]], [[-0.5, 0.1], [0.5, 1]]),
            [[-0.5, -0.5], [0, 0.1]],
        )
        self.assertEqual(intervals.excitation_from_ratio(3, 10, 2), (3 / 12, 3 / 8))

    def test_isolated_atom_and_compact_counterexamples(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )
        from quantum.electron_current.collision_light import readout

        atoms = readout.archive(m.DATA / "atoms.json")
        old, revised = [
            atoms["targets"][k]["p_levels"][1]["f"] for k in ("n34-r28-old", "n34-r40")
        ]
        exact = atoms["exact_1s3p"]
        self.assertGreater(old / exact - 1, 0.09)
        self.assertLess(abs(revised / exact - 1), 0.00025)
        for label in ("scalar_r2", "quadrupole"):
            self.assertAlmostEqual(
                atoms["targets"]["n12-r40"]["additional_static"][label],
                atoms["exact_additional"][label],
                places=8,
            )
        self.assertAlmostEqual(
            atoms["targets"]["n8-r40"]["polarizability"], 4.5, places=8
        )
        self.assertLess(atoms["targets"]["n6-r40"]["oscillator_sum"], 0.5)
        for count, expected in [
            (6, (8, 1, 5, 0)),
            (7, (15, 1, 6, 0)),
            (8, (16, 1, 5, 0)),
            (12, (17, 2, 12, 2)),
            (34, (17, 3, 11, 3)),
        ]:
            self.assertEqual(
                tuple(
                    m.panel(e, total, count=count)["metrics"]["within_two"]
                    for e in (54.4, 19.6)
                    for total in (False, True)
                ),
                expected,
            )

    def test_target_sensitivity_is_larger_than_detector_integration_error(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        primary, second = [m.result(n, 40, 54.4)["laws"]["raw"] for n in (34, 36)]
        other = m.result(34, 28, 54.4)["laws"]["raw"]
        self.assertAlmostEqual(primary["angles"]["30"]["3p"], 0.0294176, places=5)
        self.assertAlmostEqual(other["angles"]["30"]["3p"], 0.030717, places=5)
        upper = 2 * m.rows(54.4, True)[2]["upper"] - m.rows(54.4, True)[2]["observed"]
        self.assertLess(primary["totals"]["224"]["3d"], upper)
        self.assertGreater(second["totals"]["224"]["3d"], upper)
        self.assertGreater(
            second["totals"]["224"]["3d"] - primary["totals"]["224"]["3d"], 0.008
        )
        for study in (primary, second, other):
            self.assertLess(study["flux_error"], 1e-8)
            self.assertLess(
                abs(study["totals"]["144"]["3d"] - study["totals"]["224"]["3d"]), 1e-9
            )
        delta = sum(second["by_J"]["3d"]["partial_waves"][5:10]) - sum(
            primary["by_J"]["3d"]["partial_waves"][5:10]
        )
        self.assertAlmostEqual(delta, 0.00464, places=5)

    def test_calibration_and_original_measurement_are_both_required_for_credit(self):
        from copy import deepcopy
        from simulator import parity
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements as old,
        )
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )
        from quantum.electron_current.collision_light.response import mixture

        for kind, mode in (
            ("raw", "raw"),
            ("coulomb", "calibrated"),
            ("uniform", "uniform"),
        ):
            before = old.report(kind)
            after = m.panel(54.4, False, mode)
            self.assertTrue(parity.same_measurement(before, after))
            wrong = deepcopy(after)
            wrong["comparison"]["points"][0]["observed_lower"] += 0.001
            self.assertFalse(parity.same_measurement(before, wrong))
            if mode != "raw":
                self.assertEqual(
                    after["external_training"], list(mixture.measurements())
                )
                self.assertEqual(len(after["external_training"]), 25)
                for key in ("external_training", "material_calibration"):
                    trial = deepcopy(after)
                    if key == "external_training":
                        trial[key][0]["upper"] += 0.1
                    else:
                        trial[key]["strength"] += 0.01
                    self.assertFalse(parity.same_measurement(before, trial))

    def test_lower_energy_scale_and_alternate_standard_calculations(self):
        from simulator import parity
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        angles = m.registered("hydrogen-spectral-19-angular")
        total = m.registered("hydrogen-spectral-19-total")
        self.assertEqual(angles["standard"]["metrics"]["within_two"], 11)
        self.assertEqual(total["standard"]["metrics"]["within_two"], 1)
        self.assertEqual(angles["other_references"]["wang"]["within_two"], 13)
        self.assertEqual(total["other_references"]["ccc"]["within_two"], 3)
        scale = angles["common_scale"]["hajduch"]["2"]
        self.assertGreater(scale["lower"], 1.07)
        self.assertLess(scale["upper"], 0.851)
        self.assertFalse(scale["feasible"])
        self.assertTrue(
            any(
                (not finite and reference)
                for _, finite, reference in parity.alternate_controls(angles)
            )
        )
        self.assertTrue(
            any(
                (finite and reference)
                for _, finite, reference in parity.alternate_controls(total)
            )
        )

    def test_uniform_failure_can_only_use_a_replacement_with_the_same_training(self):
        from copy import deepcopy
        from simulator import parity
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements as old,
        )
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        for total in (False, True):
            revised = m.panel(54.4, total, "calibrated")
            for before in (
                old.report("uniform", total=total),
                m.panel(54.4, total, "uniform"),
            ):
                self.assertEqual(before["status"], "GAP")
                self.assertTrue(parity.same_measurement(before, revised))
                self.assertFalse(
                    parity.same_measurement(before, m.panel(54.4, total, "raw"))
                )
                tampered = deepcopy(revised)
                tampered["strength_input"] = "transfer"
                self.assertFalse(parity.same_measurement(before, tampered))

    def test_refitting_bound_uses_the_same_perturbed_measurement_for_both_predictions(
        self,
    ):
        from quantum.electron_current.collision_light.response.spectral_target import (
            intervals,
        )

        x0, x1 = 1.5, 2.4
        lower, upper, anchor = 1.2, 1.8, 2.0
        bound = intervals.minimum_loss_change(lower, upper, anchor, x0, x1, 0.3, 0.5)

        def loss(u):
            return (u / (0.3 if u < 0 else 0.5)) ** 2

        samples = [
            loss(p - x) - loss(anchor - x)
            for p in (1.2, 1.4, 1.6, 1.8)
            for x in (1.5, 1.7, 1.9, 2.1, 2.4)
        ]
        self.assertLessEqual(bound, min(samples) + 1e-14)
        self.assertAlmostEqual(bound, -1.0)

    def test_control_reports_identify_transferred_strength_and_alternative_atom(self):
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        for n, radius, mode in ((12, 40, "raw"), (34, 28, "raw"), (34, 40, "transfer")):
            report = m.panel(54.4, False, mode, count=n, radius=radius)
            self.assertNotIn(report["case"], m.CASES)
            self.assertEqual(report["atomic_input"]["states"], n)
            self.assertEqual(report["atomic_input"]["bound_radius"], radius)

    def test_allowed_strengths_reach_all_six_ratios_and_miss_the_100_degree_sum(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        bounds = readout.archive(m.DATA / "strength-bounds.json")
        calibration = readout.archive(m.DATA / "training-envelope.json")
        self.assertEqual(bounds["strength_range"], [-1, 1])
        target = next(
            r for r in bounds["settings"] if (r["energy"], r["angle"]) == (54.4, 100)
        )
        self.assertTrue(target["reference_inside"])
        self.assertLess(target["excitation_range"][1], 0.00504)
        self.assertAlmostEqual(target["excitation_window"][0], 0.00542)
        self.assertEqual(target["outer_strengths"], [])
        six = bounds["groups"]["six_ratios"]
        allowed = six["outer_strengths"]
        for g in (0, calibration["nominal"], six["midpoint_witness"]):
            self.assertTrue(any(a <= g <= b for a, b in allowed))
        self.assertGreater(six["accepted_midpoints"], 0)
        self.assertEqual(bounds["groups"]["original_pair"]["outer_strengths"], [])
        for name, result in calibration["boxes"].items():
            for fit in result["coherent_lower_central_upper"]:
                self.assertTrue(
                    any(
                        lo <= fit["strength"] <= hi
                        for lo, hi in result["outer_strengths"]
                    )
                )
            rows = bounds["calibrated_fit_sensitivity"][name]
            row = next(r for r in rows if (r["energy"], r["angle"]) == (54.4, 100))
            self.assertEqual(row["status"], "all enclosed fits miss")

    def test_strength_certificate_uses_the_same_detector_at_two_known_strengths(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        cert = readout.archive(m.DATA / "strength-bounds.json")
        self.assertEqual(len(cert["settings"]), 28 + 11 + 6)
        for r in cert["settings"]:
            laws = m.result(34, 40, r["energy"])["laws"]
            for mode in ("raw", "calibrated"):
                reference = laws[mode]["low"][str(r["angle"])]["excitation"]
                self.assertAlmostEqual(r["predictions"][mode], reference, places=8)
                lo, hi = r["excitation_range"]
                self.assertLessEqual(lo, reference)
                self.assertGreaterEqual(hi, reference)
            if "published_ratio" in r:
                ratio = r["published_ratio"]
                self.assertAlmostEqual(
                    r["reference"] * ratio["reference"], ratio["elastic"]
                )

    def test_six_ratios_and_all_three_molecular_reductions_use_the_unadjusted_atom(
        self,
    ):
        from copy import deepcopy
        from simulator import evidence, parity
        from quantum.electron_current.collision_light import records
        from quantum.electron_current.collision_light.response import experiment
        from quantum.electron_current.collision_light.response.spectral_target import (
            measurements as m,
        )

        result = m.registered("hydrogen-seeded-target-ratio")
        self.assertEqual(result["metrics"]["within"], 6)
        self.assertEqual(len(result["molecular_reductions"]), 18)
        self.assertTrue(
            all(r["candidate_inside"] for r in result["molecular_reductions"])
        )
        for r in result["comparison"]["points"]:
            self.assertAlmostEqual(r["elastic"] / r["excitation"], r["hajduch"])
        for old in (
            evidence.hydrogen_impact(True),
            records.collision("ratio"),
            experiment.ratio_report(),
        ):
            self.assertTrue(parity.same_measurement(old, result))
            for key in ("molecular", "excitation", "reference", "strength"):
                altered = deepcopy(result)
                if key == "molecular":
                    altered["molecular_reductions"][0]["quoted"] *= 2
                elif key == "excitation":
                    altered["comparison"]["points"][2]["excitation"] *= 1.01
                elif key == "reference":
                    altered["comparison"]["points"][0]["standard"] = 10.0
                else:
                    altered["material_calibration"]["strength"] = 0.1
                self.assertFalse(parity.same_measurement(old, altered))
