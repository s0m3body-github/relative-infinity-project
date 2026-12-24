import csv
import json
from math import erf, sqrt
from pathlib import Path
from statistics import median
import unittest

from gravity.compact_binary.j0651.secondary import orbit
from gravity.compact_binary.j0651.secondary.quadrature import diagnostics as d

STUDY = Path(d.__file__).parent


def saved(name):
    return json.loads((STUDY / "results" / name).read_text())


class IndependentLineAndClock(unittest.TestCase):
    def test_secondary_eclipse_delay_has_an_independent_signed_control(self):
        prediction = d.circular_eclipse_delay(86400 * 0.1160154352, 176.1, 210.4)
        self.assertAlmostEqual(prediction, 0.365, places=3)
        self.assertLess(-0.79 - prediction, -4.5 * (0.24**2 + 0.08**2) ** 0.5)
        near = d.circular_eclipse_delay(765.20645536, 616.9, 318.43147)
        far = d.circular_eclipse_delay(765.20645536, 616.9, 346.33479)
        self.assertAlmostEqual(far - near, 0.02267065, places=7)
        self.assertAlmostEqual(
            d.eccentricity_projection(765.20645536, far - near), 0.0000465377, places=10
        )
        stored = saved("relative-delay.json")
        self.assertAlmostEqual(
            stored["css41177"]["circular_from_velocities_s"], prediction
        )
        p = stored["j0651"]["measured_percentiles_s"]
        self.assertLess(p[1], near)
        self.assertGreater(p[3], far)

    def test_manifest_and_centroids_account_for_every_science_exposure(self):
        with (STUDY / "data/gemini-files.csv").open() as stream:
            manifest = list(csv.DictReader(stream))
        with (STUDY / "data/gemini-photometry.csv").open() as stream:
            measured = list(csv.DictReader(stream))
        self.assertEqual(len(measured), 691)
        self.assertEqual(
            {r["filename"] for r in measured},
            {r["filename"] for r in manifest if r["kind"] == "science"},
        )
        self.assertEqual(sum(r["kind"] == "flat" for r in manifest), 4)
        self.assertEqual(sum(int(r["bytes"]) for r in manifest), 1011649901)
        decisions = []
        for date, band in sorted({(r["utstart"][:10], r["filter"]) for r in measured}):
            block = [
                r
                for r in measured
                if r["utstart"].startswith(date) and r["filter"] == band
            ]
            x, y = (
                [float(r[k]) for r in block]
                for k in ("target_minus_ref_x", "target_minus_ref_y")
            )
            decisions.extend(
                r["filename"]
                for r, u, v in zip(block, x, y)
                if (u - median(x)) ** 2 + (v - median(y)) ** 2 > 1.5**2
            )
        self.assertEqual(decisions, ["N20120316S0108.fits.bz2"])
        self.assertEqual(saved("roche-geometry.json")["omitted_centroids"], decisions)
        self.assertEqual(saved("all_seven-geometry.json")["best"]["data_points"], 691)

    def test_held_orbits_score_the_saved_flux_predictions(self):
        check = saved("held-cycles.json")
        with (STUDY / "results/cycle-predictions.csv").open() as stream:
            points = list(csv.DictReader(stream))
        held = [r for r in points if r["sample"] == "held"]
        self.assertEqual((len(held), len(points) - len(held)), (157, 533))
        self.assertTrue(
            all((int(r["cycle"]) % 4 == 0) == (r["sample"] == "held") for r in points)
        )
        self.assertEqual(sorted({int(r["cycle"]) for r in held}), check["held_cycles"])
        for label, model in check["fits"].items():
            residual = sum(
                ((float(r["relative_flux"]) - float(r[label])) / float(r["error"])) ** 2
                for r in held
            )
            self.assertAlmostEqual(residual, model["held_chi2"], places=9)
        for delta in check["contrasts"].values():
            self.assertLess(abs(delta["high_minus_low"]), delta["cluster_scatter"])

    def test_magnesium_injections_and_hydrogen_controls_on_each_night(self):
        data = saved("magnesium.json")
        for line in ("MgII", "MgI"):
            result = data["runs"]["nominal"][line]
            for n, count in (("20110903", 91), ("20110904", 103)):
                trial = result["nights"][n]
                self.assertEqual(trial["exposures"], count)
                self.assertAlmostEqual(
                    trial["injection_kms"]["noiseless"], data["rival_kms"][1]
                )
                self.assertIn(trial["injection_kms"]["actual_residual"], (100, 700))
                self.assertLess(trial["max_line_rival_distance"], 0.021)
                positive = data["bright_hydrogen"][n]
                self.assertLess(
                    abs(positive["fit"]["amplitude"] - 616.9),
                    2 * positive["fit"]["cluster_sd"],
                )
                self.assertLess(positive["test_chi2_minus_stationary"], -500)
            self.assertGreater(result["held_nights"][1]["test_chi2_minus_null"], 0)

    def test_witnesses_reproduce_the_same_measured_band_and_protect_the_old_miss(self):
        low, high = orbit.forecast()["observed_band_1e12"]
        for case in ("roche", "free_modulation", "gravity_darkening"):
            runs = saved(case + "-design.json")
            for row in runs:
                for law, witness in row["clock"].items():
                    t = witness["theta"]
                    rate = (
                        orbit.optical_decay(
                            t[9], witness["k2"], t[2], t[0], t[1], witness["spin"]
                        )[law]
                        * 1e12
                    )
                    self.assertAlmostEqual(rate, witness["rate"], places=8)
                    self.assertTrue(low - 1e-8 <= rate <= high + 1e-8)
                    self.assertGreaterEqual(witness["cost"], -1e-5)
            nominal = {
                r["target_kms"]: r["clock"] for r in runs if r["primary_sd_kms"] == 5
            }
            self.assertLess(nominal[346.33479]["reference"]["cost"], 1)
            self.assertGreater(
                nominal[312.0]["candidate"]["cost"]
                - nominal[312.0]["reference"]["cost"],
                9.0,
            )
        common = saved("relative-delay.json")["j0651"][
            "rates_at_shared_half_feedback_and_331_1_in_1e12"
        ]
        self.assertTrue(low < common["reference"] < high)
        self.assertTrue(low < common["candidate"] < high)
        self.assertGreater(common["quarter"], high)
        resolution = saved("relative-delay.json")["j0651"][
            "fixed_geometry_resolution_1e12"
        ]
        self.assertAlmostEqual(
            resolution["half_feedback_prediction_separation"],
            common["candidate"] - common["reference"],
        )
        self.assertLess(
            resolution["half_feedback_prediction_separation"],
            resolution["measured_interval_width"],
        )
        self.assertLess(*resolution["free_feedback_overlap"])

    def test_pixel_integrates_an_unresolved_shifted_line(self):
        edges = [-2.0, -0.5, 0.25, 1.5, 3.0]
        for mu in (-0.6, 0.31):
            total = sum(
                (b - a) * d.gaussian_bin(a, b, mu, 0.8)
                for a, b in zip(edges, edges[1:])
            )
            expected = (
                erf((edges[-1] - mu) / (0.8 * sqrt(2)))
                - erf((edges[0] - mu) / (0.8 * sqrt(2)))
            ) / 2
            self.assertAlmostEqual(total, expected, places=13)

    def test_shared_preparation_brackets_the_observed_rate(self):
        a, b = d.spin_interval(
            616.9, 315.24711, 84.4, 0.22567754, 0.08637793, "reference"
        )
        band = (-9.522499889805811, -8.455743383895406)
        self.assertAlmostEqual(a, -8.544474, places=5)
        self.assertLess(a, band[1])
        self.assertGreater(b, band[1])
        c, _ = d.spin_interval(
            616.9, 315.24711, 84.4, 0.22567754, 0.08637793, "candidate"
        )
        self.assertGreater(c, band[1])
