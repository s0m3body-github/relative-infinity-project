import csv
import json
import unittest
from pathlib import Path
from math import pi, sin, radians, sqrt

from gravity.compact_binary.j0651.secondary.scale import physical
from gravity.compact_binary.j0651.secondary import orbit

STUDY = Path(physical.__file__).parent


def record(name):
    return json.loads((STUDY / "results" / (name + ".json")).read_text())


def measurements(name):
    with (STUDY / "data" / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


class OpticalScale(unittest.TestCase):
    def test_radius_and_surface_acceleration_recover_both_speeds(self):
        k1, k2, p, i, r = 617.0, 331.0, 765.2, 85.0, 0.218
        axis = (k1 + k2) * p / (2 * pi * sin(radians(i)))
        grav = (2 * pi / p) ** 2 * axis * k2 / (k1 + k2) / r**2 * 1e5
        self.assertAlmostEqual(physical.gravity_velocity(grav, p, r, i), k2)
        self.assertAlmostEqual(10 ** physical.log_gravity(k2, p, r, i), grav, places=6)
        radius_km = axis * r
        theta = radius_km / physical.AU_KM * 1000 * 1.07
        self.assertAlmostEqual(physical.parallax(theta, p, k1, k2, r, i), 1.07)

    def test_finite_shutter_and_signed_drift(self):
        self.assertAlmostEqual(physical.attenuation(0, 765.0), 1)
        self.assertAlmostEqual(physical.attenuation(765.0, 765.0), 0)
        self.assertLess(physical.attenuation(901.0, 765.0), 0)

    def test_reconstruct_published_velocity_residuals_at_actual_times(self):
        p = orbit.early_clock()[1]
        campaigns = record("velocities")
        for name, tag, seconds, count in [
            ("mmt-2011", "early_135s", 135, 27),
            ("mmt-2012", "later_90s", 90, 78),
        ]:
            data = measurements(name)
            result = campaigns[tag]
            f = result["fit"]
            self.assertEqual(len(data), count)
            self.assertEqual(f["n"], count)
            chi = 0.0
            for row, stored in zip(data, f["residuals_kms"], strict=True):
                t, v, sd = map(float, row.values())
                night = result["nights"].index(int(t))
                ph = (t - result["nights"][0]) * 86400 / p * 2 * pi + f["phases"][night]
                delta = (
                    f["means"][night]
                    + f["amplitude"] * physical.attenuation(seconds, p) * sin(ph)
                    - v
                )
                self.assertAlmostEqual(delta, stored, places=7)
                chi += (delta / sd) ** 2
            self.assertAlmostEqual(f["chi2"], chi, places=6)
        later = campaigns["later_90s"]
        self.assertAlmostEqual(later["fit"]["amplitude"], 615.05, places=2)
        d = later["delete_night"]
        spread = sqrt(2 * sum((x - sum(d) / 3) ** 2 for x in d) / 3)
        self.assertAlmostEqual(spread, later["delete_sd"])
        self.assertGreater(spread, 2 * later["fit"]["formal_sd"])

    def test_same_sloan_shutters_measure_orbital_smear_and_leave_faint_velocity_open(
        self,
    ):
        nom = record("sloan-nominal")
        ctrl = record("spectral-controls")
        static = record("sloan-static_same_phase")
        self.assertEqual(len(nom["shutters"]), 10)
        self.assertEqual(len({s["night"] for s in nom["shutters"]}), 3)
        self.assertTrue(
            all(s["duration"] > orbit.early_clock()[1] for s in nom["shutters"])
        )
        self.assertEqual(
            nom["fit"]["params"][3], static["configuration"]["fixed_phase"]
        )
        self.assertAlmostEqual(
            static["fit"]["params"][1] - nom["fit"]["params"][1], 0.47924, places=4
        )
        self.assertLess(
            abs(nom["fit"]["params"][1] - record("sloan-fine")["fit"]["params"][1]),
            0.0001,
        )
        self.assertGreater(
            sqrt(ctrl["jackknife_covariance_TkK_logg"][1][1]),
            2 * nom["fit"]["errors"][1],
        )
        direct = ctrl["direct_secondary_312_350"]
        self.assertLess(direct["distance_sigma"], 0.052)
        self.assertLess(direct["chi2_high_minus_low"], 0)
        self.assertEqual(ctrl["held_alpha_core"]["nominal"]["n"], 694)
        self.assertGreater(ctrl["held_alpha_core"]["nominal"]["chi2"], 1350)

    def test_surface_flux_and_refinement(self):
        surface = record("surface-check")
        for row in surface["refinements"]:
            self.assertAlmostEqual(row["volume_ratio"], 1, places=8)
            exact = 1 - 2 * (1 + surface["q"]) * surface["r1"] ** 3 / 3
            self.assertAlmostEqual(row["gauss_flux"], exact, places=7)
            self.assertAlmostEqual(row["log_shift"], -0.01436, places=4)

    def test_published_quadrature_difference_is_a_signed_calibration_failure(self):
        runs = {x["case"]: x for x in record("phase-pressure")}
        observed = json.loads((STUDY / "data/mmt-atmosphere.json").read_text())
        lines = measurements("mmt-2012")
        self.assertEqual(
            runs["nominal"]["selected"],
            sum(abs(float(x["velocity_kms"])) > 500 for x in lines),
        )
        self.assertEqual(runs["nominal"]["all"], len(lines))
        self.assertIsNone(observed["contrast_covariance"])
        for r in runs.values():
            a, b = r["fits"]
            self.assertAlmostEqual(b["logg"] - a["logg"], r["apparent_logg_shift"])
            self.assertAlmostEqual(
                b["temperature_K"] - a["temperature_K"], r["apparent_temp_shift_K"]
            )
        nom = runs["nominal"]
        fine = runs["fine"]
        self.assertLess(
            abs(fine["apparent_logg_shift"] - nom["apparent_logg_shift"]), 0.00001
        )
        self.assertLess(
            abs(fine["apparent_temp_shift_K"] - nom["apparent_temp_shift_K"]), 0.01
        )
        self.assertAlmostEqual(
            nom["apparent_logg_shift"] - observed["quadrature_minus_all_logg_dex"],
            -0.06788,
            places=5,
        )
        self.assertAlmostEqual(
            nom["apparent_temp_shift_K"]
            - observed["quadrature_minus_all_temperature_K"],
            509.21,
            places=2,
        )
        self.assertLess(abs(runs["null"]["apparent_temp_shift_K"]), 0.001)
        self.assertLess(abs(runs["null"]["apparent_logg_shift"]), 1e-7)

    def test_independent_keck_nights_and_paired_detector_injections(self):
        runs = {x["case"]: x for x in record("keck-pressure")}
        nom = runs["nominal"]
        self.assertEqual([x["n_exposures"] for x in nom["fits"]], [454, 178])
        self.assertEqual(len(nom["delete_one_orbit"]), 22)
        shifts = [b["logg"] - a["logg"] for a, b in nom["nights"].values()]
        self.assertLess(min(shifts), -0.20)
        self.assertGreater(max(shifts), 0.08)
        cov = nom["paired_covariance_K_dex"]
        self.assertGreater(cov[0][0] * cov[1][1], cov[0][1] ** 2)
        self.assertAlmostEqual(nom["paired_errors"][1], sqrt(cov[1][1]))
        self.assertLess(abs(0.07 - nom["delta_K_dex"][1]), nom["paired_errors"][1])
        self.assertEqual(runs["noiseless_null"]["delta_K_dex"], [0.0, 0.0])
        for noisefree, observed in zip(
            runs["noiseless_injected"]["delta_K_dex"],
            [
                a - b
                for a, b in zip(
                    runs["observed_injected"]["delta_K_dex"], nom["delta_K_dex"]
                )
            ],
            strict=True,
        ):
            self.assertGreater(noisefree * observed, 0)
        self.assertGreater(
            runs["curved"]["delta_K_dex"][1] - nom["delta_K_dex"][1], 0.1
        )

    def test_clock_witnesses_use_the_same_unadjusted_radiation_laws(self):
        rows = record("joint-pressure")
        band = orbit.forecast()["observed_band_1e12"]
        for row in rows:
            for law, w in row["clock"].items():
                t = w["theta"]
                k2 = w["k2"]
                rate = (
                    1e12
                    * orbit.optical_decay(t[9], k2, t[2], t[0], t[1], w["spin"])[law]
                )
                self.assertAlmostEqual(rate, w["rate"], places=6)
                self.assertGreaterEqual(rate, band[0] - 1e-5)
                self.assertLessEqual(rate, band[1] + 1e-5)
        n = next(r for r in rows if r["shape"] == "roche" and r["source"] == "sloan")
        self.assertAlmostEqual(n["clock"]["candidate"]["cost"], 0.17412, places=4)
        self.assertAlmostEqual(n["clock"]["reference"]["cost"], 0.04509, places=4)
        self.assertGreater(n["clock"]["quarter"]["cost"], 6)
        d = [
            r
            for r in record("paired-velocity-design")
            if r["rho"] == 0 and r["k2"] == 312.0
        ]
        self.assertEqual(len(d), 2)
        self.assertGreater(d[0]["clock"]["candidate"]["cost"], 13)
        self.assertLess(d[1]["clock"]["candidate"]["cost"], 3.3)

    def test_gaia_scores_the_same_optical_geometry_without_fitting_its_parallax(self):
        rows = record("angular-radius")
        a = measurements("gaia")[-1]
        pi = float(a["parallax_mas"]) - float(a["tentative_bias_mas"])
        nominal = [
            r
            for r in rows
            if r["shape"] == "roche"
            and r["source"] == "sloan"
            and r["photometry"] == "nominal"
        ]
        rr = {
            r["source_fit"]: r
            for r in nominal
            if r["t1"] == nominal[0]["t1"]
            and r["t2"] == 8700
            and r["logg"] == nominal[0]["logg"]
        }
        for law in ("reference", "candidate", "quarter"):
            r = rr[law]
            self.assertAlmostEqual(
                r["parallax_mas"] - pi, r["gaia_bias_corrected_residual_mas"]
            )
            self.assertAlmostEqual(r["chi2"], min(m["chi2"] for m in r["phase_minima"]))
            self.assertEqual(sum(r["epoch_counts"][5:]), 65)
        self.assertLess(
            abs(rr["reference"]["parallax_mas"] - rr["candidate"]["parallax_mas"]),
            0.08 * float(a["error_mas"]),
        )
        profile = [
            r
            for r in rr.values()
            if r["source_fit"].startswith("profile-") and r["optical_cost"] <= 1
        ]
        self.assertGreater(len(profile), 3)
        self.assertLess(
            min(r["parallax_mas"] for r in profile), rr["candidate"]["parallax_mas"]
        )
        self.assertGreater(
            max(r["parallax_mas"] for r in profile), rr["reference"]["parallax_mas"]
        )

    def test_eclipse_calibrated_secondary_light_faces_both_mmt_readings(self):
        runs = {x["case"]: x for x in record("phase-pressure")}
        for mode, level in [
            ("dim_companion", 0.035),
            ("measured_light", 0.037),
            ("bright_companion", 0.039),
        ]:
            row = runs[mode]
            self.assertAlmostEqual(row["g_fraction_after"], level)
            self.assertAlmostEqual(
                row["g_fraction_before"], runs["nominal"]["g_fraction_before"]
            )
            self.assertLess(abs(row["apparent_logg_shift"]), 0.01)
            self.assertLess(abs(row["apparent_temp_shift_K"]), 55)

        measured = runs["measured_light"]
        self.assertAlmostEqual(measured["r_fraction_after"], 0.05209, places=5)
        self.assertAlmostEqual(measured["secondary_gain"], 1.26926, places=5)
        self.assertAlmostEqual(measured["apparent_logg_shift"], 0.00459, places=5)
        self.assertGreater(measured["apparent_temp_shift_K"], 0)

    def test_pressure_scale_on_another_double_lined_binary(self):
        reference = json.loads((STUDY / "data/css-atmosphere.json").read_text())
        results = record("css-pressure")
        both = {r["case"]: r for r in results if len(r["plates"]) == 2}
        measured = reference["secondary_kms_for_scoring"]
        for row in results:
            f = row["optical"]
            self.assertAlmostEqual(
                row["predicted_minus_observed_kms"], f["k2"] - measured
            )
            self.assertAlmostEqual(
                row["cost"], row["at_measured_velocity"]["chi2"] - f["chi2"]
            )
        self.assertAlmostEqual(both["nominal"]["optical"]["k2"], 201.79, places=2)
        self.assertLess(abs(both["openwd"]["predicted_minus_observed_kms"]), 1)
        for tag in ("nominal", "openwd"):
            self.assertGreater(
                both[tag]["optical"]["temp_K"] - reference["hst_primary_temperature_K"],
                1700,
            )
        self.assertGreater(
            both["cool"]["optical"]["k2"] - both["warm"]["optical"]["k2"], 35
        )
