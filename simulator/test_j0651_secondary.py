from math import pi, radians, sin
import unittest

from gravity.compact_binary.j0651 import records as eclipses
from gravity.compact_binary.j0651.secondary import orbit
from gravity.compact_binary.strong_fall.moving_shell.stress.delay import impedance


class OpticalVelocities(unittest.TestCase):
    def test_equal_and_unequal_binaries_reproduce_dimensional_work(self):
        for period, m1, m2, rad1, rad2, inc in (
            (765.2065, 0.255, 0.497, 0.037, 0.014, 84.4),
            (1000.0, 0.41, 0.41, 0.021, 0.018, 70.0),
            (980.0, 0.63, 0.28, 0.014, 0.033, 89.0),
        ):
            total = m1 + m2
            axis = (eclipses.T_SUN * total * (period / (2 * pi)) ** 2) ** (1 / 3)
            projected = 2 * pi * axis * orbit.C_KMS * sin(radians(inc)) / period
            k1, k2 = projected * m2 / total, projected * m1 / total
            r1, r2 = [r * eclipses.R_SUN_SECONDS / axis for r in (rad1, rad2)]
            self.assertAlmostEqual(orbit.primary_mass(period, k1, k2, inc), m1)
            for spin in (0, 0.5, 1):
                old = impedance.circular(period, m1, m2, rad1, rad2, spin)
                new = orbit.optical_decay(k1, k2, inc, r1, r2, spin)
                for key in ("candidate", "quarter", "reference"):
                    self.assertAlmostEqual(new[key] / old[key], 1, places=12)

    def test_velocity_cut_and_star_labels(self):
        limit = orbit.cut_velocity(765.2065, 0.255, 616.9, 84.4)
        self.assertAlmostEqual(limit, 315.247, places=2)
        self.assertAlmostEqual(orbit.primary_mass(765.2065, 616.9, limit, 84.4), 0.255)
        with self.assertRaises(ValueError):
            orbit.optical_decay(616.9, 300, 0, 0.225, 0.086, 0)


class KeckVelocityData(unittest.TestCase):
    def test_clock_window_endpoints_and_old_failure(self):
        forecast = orbit.forecast()
        r1, r2 = forecast["fractional_radii"]
        band = forecast["observed_band_1e12"]
        for key, (low, high) in forecast["velocity_windows_kms"].items():
            for k, spin, target in ((low, 1, band[1]), (high, 0, band[0])):
                value = orbit.optical_decay(616.9, k, 84.4, r1, r2, spin)[key] * 1e12
                self.assertAlmostEqual(value, target, places=10)
        rates = forecast["rates_1e12"][str(forecast["cap_kms_central"])][1]
        self.assertLess(rates["reference"], band[1])
        self.assertGreater(rates["candidate"], band[1])
        self.assertGreater(rates["quarter"], rates["candidate"])
        self.assertGreater(min(forecast["minimum_log_rate_slope_per_kms"].values()), 0)
        self.assertLess(forecast["cap_corner_range_kms"][0], 305.1)

    def test_keck_cadence_real_and_injected_secondaries(self):
        import json
        from gravity.compact_binary.j0651.secondary import archive

        rows = archive.files()
        self.assertEqual(len({r["koaid"] for r in rows}), 611)
        esi = [r for r in rows if r["koaid"].startswith("ES") and r["type"] == "object"]
        self.assertEqual(len(esi), 454)
        self.assertTrue(all(float(r["shutter_s"]) == 15 for r in esi))
        results = archive.HERE / "results"
        profiles = json.loads((results / "profiles.json").read_text())
        primary = profiles["esi-default-linear"]
        self.assertEqual(primary["used"], 334)
        for key in ("esi-default-linear", "stationary-start", "tabulated-cores"):
            p = profiles[key]["primary"]
            self.assertLess(abs(p["amplitude"] - 616.9), p["cluster_sd"])
        self.assertGreater(
            abs(
                primary["primary"]["gamma"]
                - profiles["tabulated-cores"]["primary"]["gamma"]
            ),
            80,
        )
        self.assertGreater(
            abs(primary["injections"]["1"]["added_to_real_residuals_kms"] - 331.1), 100
        )
        self.assertEqual(primary["injections"]["1"]["on_noiseless_kms"], 331.1)
        self.assertLess(abs(primary["chi2_331_minus_305"]), primary["orbit_cluster_sd"])
        self.assertLess(primary["template_distance"], 0.12)
        self.assertGreater(
            max(primary["per_night"].values()) - min(primary["per_night"].values()), 350
        )
        blue = json.loads((results / "blue-bound.json").read_text())
        self.assertEqual((blue["used"], blue["used_traces"]), (45, 299))
        for normal, doubled in zip(
            blue["upper_distance"], blue["upper_distance_doubled_continuum"]
        ):
            self.assertAlmostEqual(2 * normal, doubled)
        red = json.loads((results / "red-profiles.json").read_text())
        self.assertEqual(red["nominal"]["injections"]["1"][0], 331.1)
        self.assertGreater(abs(red["nominal"]["injections"]["1"][1] - 331.1), 100)
