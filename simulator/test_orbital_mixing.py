import unittest
from math import sqrt


class OrbitalMixingTests(unittest.TestCase):
    def test_one_step_is_reversible_and_flux_preserving(self):
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            contact,
        )

        visible = [0.11 + 0.17j, -0.24j, 0.12]
        hidden = [0.07, 0.08 - 0.21j]
        coupling = [[0.12, -0.3], [0.08, 0.14], [-0.21, 0.09]]
        dipole = [0.4, -0.23]
        b, h = contact.apply(visible, hidden, coupling, dipole, 0.65)
        self.assertAlmostEqual(
            sum(abs(v) ** 2 for v in b + h), sum(abs(v) ** 2 for v in visible + hidden)
        )
        old = contact.apply(b, h, coupling, dipole, -0.65)
        for actual, expected in zip(old[0] + old[1], visible + hidden, strict=True):
            self.assertAlmostEqual(actual, expected)
        b, h = contact.apply([0.0, 1.0], [], [[], []], [1.0], 2.0)
        self.assertAlmostEqual(b[0], 1j)
        self.assertAlmostEqual(b[1], 0)
        self.assertEqual(h, [])

    def test_point_evaluation_bound_includes_fixed_tail(self):
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            supply,
        )
        from math import pi

        self.assertAlmostEqual(supply.kernel(0, 10), 1 / (4 * pi))
        self.assertAlmostEqual(supply.lower_integral(1, 0.2, 4), 0.16)
        self.assertEqual(supply.lower_integral(0.01, 0.2, 4), 0)

    def test_elastic_donor_uses_the_identity_and_pays_for_excitation(self):
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            contact,
        )

        # A purely unscattered incoming wave has S_gg=1 and scattered column zero.
        b, h, elastic = contact.with_elastic(
            [0j, 0j], [], 1 + 0j, [[], []], [0.0], [1.0, 0.0], 2.0
        )
        self.assertAlmostEqual(b[0], 1j)
        self.assertAlmostEqual(b[1], 0j)
        self.assertAlmostEqual(elastic, 0j)
        self.assertEqual(h, [])
        scattered = elastic - 1
        self.assertAlmostEqual(abs(1 + scattered) ** 2 + sum(abs(x) ** 2 for x in b), 1)

        from quantum.electron_current.collision_light.response.material_channels import (
            model,
        )

        data = model.material(34)
        for angular in ("0", "7", "40"):
            row = data["partials"]["100.0"][angular]
            actual, _ = model.update_sector(
                data, "100.0", angular, "elastic-mixed", 0.081
            )
            self.assertEqual(len(actual), len(row["open"]))
            for spin in (0, 1):
                before = sum(abs(complex(*c[2 + spin])) ** 2 for c in row["open"])
                after = sum(abs(z[spin]) ** 2 for z in actual.values())
                self.assertAlmostEqual(after, before, places=13)

    def test_supply_witness_excludes_both_frozen_proposals_and_target_spaces(self):
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            supply,
        )
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
        )

        for n in (34, 36):
            for kind in ("raw", "coulomb"):
                g = measurements.calibration(n, kind)
                for order in (144, 224):
                    result = supply.analyze(n, kind, g, order)
                    for name, ceiling in (
                        ("completed", "completed_supply"),
                        ("bare", "bare_supply_upper"),
                    ):
                        self.assertGreater(
                            result["partial_wave_limits"][name]["required_supply"],
                            result[ceiling] + 0.018,
                        )
                    self.assertGreater(result["required_supply"], 2.5739)
        self.assertAlmostEqual(
            supply.weighted_lower(
                [dict(s_lower=1.0, tail_norm=0.0)],
                [[1.0, 0.0]],
                [[1.0, 0.0], [0.0, 0.0]],
                dict(angle_weights=[1.0], wave_weights=[2.0, 9.0]),
            ),
            1.0,
        )

    def test_strength_is_calibrated_with_the_original_input_panel(self):
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
            model,
        )
        from quantum.electron_current.collision_light.response.orbital_mixing.contact import (
            DATA,
        )
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response import mixture
        from statistics import median

        for n, missing in ((34, 5), (36, 6)):
            fit = readout.archive(DATA / f"fit{n}.json")
            roots = fit["elastic-mixed"]["historical"]["1"]["rows"]
            self.assertEqual(len(roots), 25)
            self.assertEqual(sum(r["lower"] is None for r in roots), missing)
            self.assertEqual(
                median(r["observed"] for r in roots),
                measurements.calibration(n, "elastic-mixed", "historical"),
            )
            with self.assertRaises(ValueError):
                measurements.calibration(n, "mixed", "historical")
            for kind in model.DIPOLE_CONTACTS:
                g = measurements.calibration(n, kind)
                wave = model.wave_model(n, kind, g)
                panel = list(mixture.measurements())
                model_values = [
                    readout.intensities(wave, 100, r["angle_deg"])["excitation"]
                    for r in panel
                ]
                for actual, spectral in zip(
                    model_values, fit[kind]["predictions"], strict=True
                ):
                    self.assertAlmostEqual(actual, spectral, places=10)
                self.assertAlmostEqual(
                    fit[kind]["summed_squared_bars"],
                    sum(
                        mixture.signed_error(v, r) ** 2
                        for v, r in zip(model_values, panel, strict=True)
                    ),
                    places=8,
                )
        wave = model.wave_model(34, "elastic-mixed", 0.0)
        raw = model.wave_model(34, "raw", 0.0)
        for k in ("elastic", "excitation"):
            self.assertAlmostEqual(
                readout.intensities(wave, 100, 60)[k],
                readout.intensities(raw, 100, 60)[k],
                places=9,
            )

    def test_measured_orbital_ratio_has_one_same_protocol_recovery(self):
        from copy import deepcopy
        from simulator import parity
        from quantum.electron_current.collision_light.response.material_channels import (
            measurements,
        )

        old = measurements.williams_ratios("s-over-p")
        new = measurements.williams_ratios("s-over-p", "mixed")
        self.assertEqual(old["metrics"]["within_two"], 2)
        self.assertEqual(new["metrics"]["within_two"], 3)
        self.assertEqual(new["standard"]["metrics"]["within_two"], 10)
        self.assertTrue(parity.same_measurement(old, new))
        modified = deepcopy(new)
        modified["material_calibration"]["energy_eV"] = 54.4
        self.assertFalse(parity.same_measurement(old, modified))

    def test_quench_counts_include_cascades_and_the_source_normalization(self):
        from math import pi
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            quench,
        )

        self.assertAlmostEqual(
            quench.yield_in_plot_units({"2s": 0.3, "3p": 0.1}), 0.323 / pi
        )
        report = quench.report()
        self.assertEqual(report["quench_calibration"]["cascade"], 0.23)
        self.assertIsNone(report["quench_calibration"]["absolute_scale_covariance"])
        points = report["comparison"]["points"]
        self.assertEqual([p["nominal_energy"] for p in points], [55, 100, 200])
        for p in points:
            e = p["nominal_energy"]
            self.assertLessEqual(p["horizontal_pixel_range"][0], e)
            self.assertGreaterEqual(p["horizontal_pixel_range"][1], e)
            self.assertLess(abs(p["quadrature_change"]), 0.00001)
            self.assertAlmostEqual(
                p["hajduch"], quench.yield_in_plot_units(p["integrated"])
            )
        self.assertLess(
            abs(points[1]["hajduch"] - points[1]["observed"]), points[1]["observed_se"]
        )
        self.assertGreater(
            points[1]["standard"] - points[1]["observed"], 4 * points[1]["observed_se"]
        )
        self.assertLess(
            abs(points[2]["hajduch"] - points[2]["observed"]),
            2 * points[2]["observed_se"],
        )
        for n in (34, 36):
            sectors = quench.extra(n)["partials"]["55.0"]
            self.assertEqual(len(sectors), 113)
            self.assertLess(max(v["defect"] for v in sectors.values()), 2e-6)
            self.assertTrue(
                all(v["original_column_difference"] is None for v in sectors.values())
            )

    def test_refined_strength_intervals_and_independent_standard(self):
        from quantum.electron_current.collision_light import readout
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            ccc,
            quench,
        )
        from quantum.electron_current.collision_light.response.orbital_mixing.contact import (
            DATA,
        )

        for n in (34, 36):
            bounds = readout.archive(DATA / f"strengths{n}.json")
            self.assertTrue(all(v["final_joint_outer"] == [] for v in bounds.values()))
        r = readout.archive(DATA / "strengths34.json")["elastic-mixed"]
        self.assertTrue(r["intervals"]["sum50 & sum54.4 & ratio"]["outer"])
        self.assertFalse(r["joint_refinement"][-1]["outer"])
        r = quench.report("ccc")
        self.assertEqual((r["status"], r["standard"]["status"]), ("PASS", "PASS"))
        for p in r["comparison"]["points"]:
            low, high = (
                2 * p["observed_lower"] - p["observed"],
                2 * p["observed_upper"] - p["observed"],
            )
            for v in [*p["ccc_endpoints"], p["ccc_loglog"], p["standard"]]:
                self.assertLessEqual(low, v)
                self.assertLessEqual(v, high)
        q = ccc.interpolation(54.4)
        self.assertEqual(q["bracket"], [48.6058, 56.6058])
        self.assertEqual([x["2p"] for x in q["endpoints"]], [2.298, 2.262])
        self.assertAlmostEqual(q["linear"]["2p"], 2.2719261, places=7)

    def test_one_gain_for_both_experiments_is_excluded_on_primary(self):
        from quantum.electron_current.collision_light.response.orbital_mixing import (
            gain,
        )

        for n in (34, 36):
            r = gain.result(n)
            self.assertGreater(r["angular_sum"][0], r["quench_pixel_outer"][1])
        a = gain.result(34)
        self.assertGreater(a["p_integral"][0], a["quench_pixel_outer"][1])
        self.assertAlmostEqual(a["p_integral"][0], 1.0743, places=4)
        self.assertAlmostEqual(a["quench"][1], 1.0471, places=3)
        b = gain.result(36)
        self.assertLess(b["p_integral"][0], b["quench"][1])
