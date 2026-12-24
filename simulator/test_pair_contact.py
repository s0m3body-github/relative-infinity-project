import unittest


class PairContact(unittest.TestCase):
    def test_equal_position_angular_coefficients_and_triplet_node(self):
        from math import pi, sqrt
        from quantum.electron_current.collision_light.response.pair_contact import (
            physics,
        )

        self.assertAlmostEqual(physics.angular_factor(0, 3, 3), 1 / sqrt(4 * pi))
        self.assertAlmostEqual(physics.angular_factor(1, 1, 0), -sqrt(3 / (4 * pi)))
        self.assertEqual(physics.angular_factor(1, 1, 1), 0)
        self.assertAlmostEqual(physics.spin_density(1, 2.0 + 1j), 0.0)
        self.assertAlmostEqual(physics.spin_density(0, 2.0 + 1j), 10.0)

    def test_a_common_singlet_wave_has_one_complex_increment(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            physics,
        )

        # A nonempty lens without either disk centre inside the other disk.
        annuli = [(0j, 0.7, 1.0), (1.5 + 0j, 0.7, 1.0)]
        w = physics.witness(annuli)
        self.assertIsNotNone(w)
        self.assertTrue(
            all(lo - 1e-12 <= abs(w - c) <= hi + 1e-12 for c, lo, hi in annuli)
        )
        self.assertIsNone(physics.witness([(0j, 0.0, 1.0), (2.1 + 0j, 0.1, 1.0)]))
        self.assertIsNotNone(physics.witness([(0j, 0.0, 1.0), (2 + 0j, 0, 1.0)]))
        self.assertIsNone(physics.witness([(0j, 0.8, 1.0), (0j, 0.0, 0.7)]))

    def test_scale_from_counts_and_ratios_uses_both_sides(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            physics,
        )

        self.assertEqual(physics.optical_window((4, 6), (0, 1), (0.25, 0.5)), (4, 24))

    def test_external_calibration_replays_both_optical_protocols(self):
        from copy import deepcopy
        from quantum.electron_current.collision_light.response.pair_contact import (
            measurements as m,
        )
        from simulator import parity

        old, revised = m.light.report(m.light.OPTICAL), m.registered(m.OPTICAL)
        self.assertEqual(
            (old["status"], revised["status"], revised["standard"]["status"]),
            ("GAP", "PASS", "PASS"),
        )
        self.assertTrue(parity.same_measurement(old, revised))
        for field in ("observed", "standard", "acceptance_upper", "ccc_bracket_eV"):
            altered = deepcopy(revised)
            altered["comparison"]["points"][0][field] = None
            self.assertFalse(parity.same_measurement(old, altered))
        for field in ("phase_scale", "energy_eV", "method", "sectors"):
            altered = deepcopy(revised)
            altered["material_calibration"][field] = None
            self.assertFalse(parity.same_measurement(old, altered))
        altered = deepcopy(revised)
        altered["absolute_calibration"]["scan_200"] = None
        self.assertFalse(parity.same_measurement(old, altered))
        altered = deepcopy(revised)
        altered["external_training"].pop()
        self.assertFalse(parity.same_measurement(old, altered))
        self.assertEqual(len(revised["external_training"]), 25)
        self.assertEqual(parity.alternate_controls(revised)[0][1:], (False, True))

    def test_energy_and_target_controls(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            measurements as m,
        )
        from quantum.electron_current.collision_light.response.spectral_target import (
            study,
            measurements as previous,
        )
        from quantum.electron_current.collision_light.response import mixture

        fit = m.readout.archive(m.DATA / "fit.json")
        for grid in ("coarse", "primary"):
            v = fit[grid]
            self.assertLessEqual(v["objective_bounds"][0], v["objective"])
            self.assertGreaterEqual(v["objective_bounds"][1], v["objective"])
            self.assertAlmostEqual(v["strength"], 0.345569, places=5)
        for n in (12, 34, 36):
            for e in (19.6, 54.4) if n == 36 else (19.6, 54.4, 50, 54, 55, 100, 200):
                law = m.result(n, 40, e)["laws"]["pair"]
                self.assertEqual(law["strength"], fit["primary"]["strength"])
                self.assertLess(law["flux_error"], 1e-10)
            integral = m.result(n, 40, 54.4)["laws"]["pair"]["totals"]["224"]["2p"]
            self.assertEqual(1.917 <= integral <= 2.343, n == 34)
        for e, expected in ((54.4, (17, 3)), (19.6, (12, 3))):
            law = m.result(34, 40, e)["laws"]["pair"]
            for total, passes in enumerate(expected):
                obs = previous.rows(e, total)
                values = [
                    (
                        law["totals"]["224"]
                        if total
                        else law["angles"][str(r["angle_deg"])]
                    )[r["orbital"]]
                    for r in obs
                ]
                z = [
                    mixture.signed_error(v, r) for v, r in zip(values, obs, strict=True)
                ]
                self.assertEqual(sum(abs(v) <= 2 for v in z), passes)
        controls = study.controls(34, "pair", lookup=m.result)
        for name, count in (
            ("50_eV_reserved", 28),
            ("six_weighted_ratios", 6),
            ("original_summed", 0),
            ("jpl_ccc", 1),
        ):
            self.assertEqual(controls["counts"][name]["finite"]["within"], count)
        self.assertEqual(len(controls["molecular_reductions"]), 18)
        self.assertTrue(
            all(
                abs(r["candidate_signed_errors"]) <= 3
                for r in controls["molecular_reductions"]
            )
        )
        self.assertLess(controls["rows"]["jpl_ccc"][1]["finite_bars"], -2)

    def test_curve_bounds_and_absent_historical_inverse(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            measurements as m,
        )

        d = m.readout.archive(m.DATA / "diagnostics34.json")
        for v in d["strengths"].values():
            self.assertEqual(v["regions"]["sum100"]["outer"], [])
            self.assertLess(v["bounds"]["sum100"]["enclosure"][1], 0.00431)
            self.assertEqual(v["regions"]["all50"]["inner"], [[-1, 1]])
            self.assertIsNotNone(v["regions"]["all50_ratio100"]["witness"])
            self.assertIsNotNone(v["regions"]["all50_six"]["witness"])
            self.assertTrue(
                all(
                    r["maximum"] < 1e-9
                    for checks in v["direct_checks"].values()
                    for r in checks
                )
            )
        u = m.readout.archive(m.DATA / "uncertainty.json")
        self.assertLess(u["arbitrary_strength"][1], 2.343)
        self.assertGreater(u["arbitrary_strength"][0], 1.917)
        self.assertEqual(len(u["missing_training_inverses"]["observed"]), 9)
        for key in ("one_bar", "two_pixels"):
            lo, hi = u["enclosures"][key]["strengths"][0]
            self.assertLess(lo, m.calibration()["strength"])
            self.assertGreater(hi, m.calibration()["strength"])

    def test_absolute_scale_and_angular_shape_are_separately_constrained(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            measurements as m,
            physics,
        )
        from quantum.electron_current.collision_light.response.angular_exchange import (
            primary,
        )
        from quantum.electron_current.collision_light import records

        optical = m.readout.archive(m.DATA / "diagnostics34.json")["optical"]
        self.assertEqual(optical["binding_angles"], [10, 20])
        sums = {r.angle: r for r in primary.points("summed")}
        for r in records.rows(
            m.DATA.parent.parent / "material_channels/data/williams1981_ratios.csv"
        ):
            s = sums[int(r["angle_deg"])]
            bands = [(s.observed - s.two_sd, s.observed + s.two_sd)]
            for k in ("s_over_p", "p_over_Q"):
                y, e = float(r[k]), float(r[k + "_2sd"])
                bands.append((y - e, y + e))
            self.assertEqual(
                list(physics.optical_window(*bands)),
                optical["by_angle"][r["angle_deg"]],
            )
        self.assertGreater(optical["intersection"][0], optical["james"][1])
        repair = m.readout.archive(m.DATA / "repair.json")
        r = repair["gain"]["angles"]["10"]
        self.assertTrue(r["reference_inside"] and r["all_gains_excluded"])
        self.assertGreater(r["required_shape"][0], r["shape_enclosure"][1])
        self.assertGreater(r["smallest_forward_shortfall_after_matching_optics"], 0.33)
        from math import pi

        self.assertAlmostEqual(repair["gain"]["cco_total"], 0.815 * pi)
        self.assertAlmostEqual(r["cco_shape"], 6.97 / (0.815 * pi))
        self.assertFalse(r["cco_joint_gain_feasible"])
        for old in repair["partial"].values():
            joint = old["reference_passing"]
            self.assertEqual(joint["witnesses"], {})
            self.assertEqual([x["j"] for x in joint["failures"]], list(range(113)))
            self.assertTrue(
                all(x.get("gap", 0) > 0 or x.get("fixed") for x in joint["failures"])
            )
        self.assertIn("0", repair["partial"]["pair"]["ratios"]["witnesses"])

    def test_all_sixteen_readings_and_both_printed_standard_curves(self):
        from quantum.electron_current.collision_light.response.pair_contact import (
            figure,
            measurements as m,
        )

        rows = list(figure.readings())
        self.assertEqual(len(rows), 16)
        self.assertEqual(
            {q["angle_deg"] for q in rows}, {10, 20, 40, 60, 80, 100, 120, 140}
        )
        self.assertEqual(
            [(q["angle_deg"], q["state"]) for q in rows if q["scholz"] is None],
            [(10, "2s")],
        )
        for q in rows:
            self.assertLess(q["lower"], q["observed"])
            self.assertGreater(q["upper"], q["observed"])
            self.assertLessEqual(q["wang_range"][0], q["wang"])
            self.assertGreaterEqual(q["wang_range"][1], q["wang"])
        for n in (12, 34, 36):
            for mode in ("raw", "transfer", "calibrated", "pair"):
                report = m.resolved(n, mode)
                self.assertEqual(report["metrics"]["within_two"], 16)
                self.assertEqual(report["standard"]["metrics"]["within_one"], 13)
                law = m.result(n, 40, 16.5)["laws"][mode]
                self.assertLess(law["crosscheck"], 1e-10)
                self.assertLess(law["flux_error"], 1e-9)
                self.assertLess(law["angular_cut_change"], 1e-4)
        report = m.registered(m.RESOLVED)
        self.assertEqual(report["metrics"]["within_one"], 13)
        p = next(
            x for x in report["comparison"]["points"] if x["setting"] == "60 deg, 2s"
        )
        self.assertLess(p["hajduch"], p["outer_bar"][0])
        self.assertGreater(p["signed_scholz_bars"], -1)
