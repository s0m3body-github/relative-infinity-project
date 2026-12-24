"""Empirical stellar calibration and the independent geometric readout of J0348."""

import json
import math
import unittest

from gravity.compact_binary.strong_fall.moving_shell.stress import records as binary
from gravity.compact_binary.strong_fall.moving_shell.stress.spectra import (
    geometry,
    records,
)


class J0348Spectra(unittest.TestCase):
    def test_radius_and_parallax_scaling(self):
        p = geometry.parallax(0.16, 6.0, 0.17)
        self.assertAlmostEqual(geometry.parallax(0.64, 6.0, 0.17), p / 2)
        self.assertAlmostEqual(
            geometry.parallax(0.16, 6.0 + math.log10(4), 0.17), 2 * p
        )
        with self.assertRaises(ValueError):
            geometry.parallax(-0.1, 6.0, 0.17)

    def test_distant_correction_and_mass_solve(self):
        sightline = records.galactic_table()
        self.assertEqual(geometry.acceleration(0, sightline), 0)
        self.assertGreater(
            geometry.acceleration(3, sightline), geometry.acceleration(1.5, sightline)
        )
        with self.assertRaises(ValueError):
            geometry.acceleration(15, sightline)
        for rate in (1, 1 / 6):
            a = geometry.forecast(rate, 11.685, 5.908, 0.174, -217.0, sightline)
            intrinsic = rate * binary.material(binary.PDAYS, a["mass"], 11.685)
            self.assertAlmostEqual(intrinsic + a["external_fs"], -217.0, places=10)
        zero = [(0, 0, 0, 0, 0), (13, 0, 0, 0, 0)]
        a, b = [
            geometry.forecast(s, 11.685, 5.908, 0.174, -217.0, zero, mu=(0, 0))
            for s in (1, 1 / 6)
        ]
        self.assertAlmostEqual(b["parallax_mas"] / a["parallax_mas"], 6 ** (-0.3))
        self.assertAlmostEqual(b["mass"] / a["mass"], 6**0.6)

    def test_spectral_witness_and_clock(self):
        fit = records.fits()
        t = fit["primary"]
        self.assertEqual(t["exposures"], 25)
        self.assertTrue(0.8 < t["chi2"] / t["dof"] < 1.2)
        self.assertLess(
            abs(
                fit["controls"]["night_1"]["log_g"]
                - fit["controls"]["night_2"]["log_g"]
            ),
            0.02,
        )
        self.assertLess(
            abs(fit["controls"]["resolved_kernel"]["mass"] - t["mass"]), 0.0001
        )
        w = fit["witness"]
        lo, hi = map(float, binary.chime_band()[2])
        self.assertLess(w["delta_chi2_scaled"], 5.99146)
        self.assertTrue(lo < binary.material(binary.PDAYS, w["mass"], w["q"]) < hi)
        self.assertGreater(fit["fixed_mass"]["radio_centre"]["delta_chi2_scaled"], 20)
        self.assertLess(fit["mass_contours"]["0"][0]["mass"], t["mass"])
        self.assertGreater(fit["mass_contours"]["0"][1]["mass"], t["mass"])

    def test_old_scalar_fails_while_directional_range_overlaps(self):
        scalar = records.scalar_report()
        directional = records.directional_report()
        self.assertEqual(
            (scalar["status"], scalar["standard"]["status"]), ("GAP", "PASS")
        )
        self.assertEqual(
            (directional["status"], directional["standard"]["status"]), ("PASS", "PASS")
        )
        self.assertGreater(scalar["metrics"]["minimum_gap"], 150)
        sp = scalar["comparison"]["points"][0]
        dp = directional["comparison"]["points"][0]
        self.assertAlmostEqual(6 * sp["hajduch"], dp["hajduch"])
        self.assertAlmostEqual(dp["hajduch"], dp["standard"], places=9)
        self.assertLess(dp["hajduch_minus_observed"], -20)
        self.assertEqual(binary.chime_report()["status"], "GAP")

    def test_independent_atmosphere_on_identical_withheld_bins(self):
        data = json.loads((records.HERE / "results" / "openwd.json").read_text())
        for degree in (1, 2):
            alternative, original = (
                data[name + str(degree)] for name in ("openwd", "warwick_overlap")
            )
            self.assertEqual(
                alternative["withheld_8A_blocks"].keys(),
                original["withheld_8A_blocks"].keys(),
            )
            self.assertEqual(len(alternative["withheld_8A_blocks"]), 102)
            self.assertAlmostEqual(
                sum(alternative["withheld_8A_blocks"].values()),
                alternative["withheld_chi2"],
            )
            self.assertGreater(
                alternative["withheld_chi2"] - original["withheld_chi2"], 35
            )
        self.assertAlmostEqual(data["openwd1"]["log_g"], 6.0, places=6)
        self.assertTrue(6.2 < data["openwd2"]["log_g"] < 6.35)

    def test_independent_parallax_and_photometry(self):
        d = records.parallax_report()
        p = d["comparison"]["points"][0]
        self.assertTrue(0.28 < p["hajduch"] < 0.34 and 0.48 < p["standard"] < 0.56)
        self.assertLess(p["observed"], 0)
        self.assertGreater(p["observed_se"], 3 * abs(p["hajduch_minus_standard"]))
        self.assertEqual((d["status"], d["standard"]["status"]), ("PASS", "PASS"))
        data = records.fits()
        self.assertEqual(len(data["photometry"]["forced"]["bands"]), 10)
        self.assertLess(
            data["photometry"]["ps1_forced"]["chi2"],
            data["photometry"]["ps1_detected"]["chi2"],
        )
        self.assertGreater(data["geo_log_se"], 0.05)
