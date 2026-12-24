"""Solar null propagation, photographic reductions and paired eclipse records."""

from fractions import Fraction as F
from unittest import TestCase

from gravity.orbits.mercury.orbit import field_ppn
from gravity.solar_deflection import eclipse, records
from simulator.evidence import evaluate


class EclipseTests(TestCase):
    def test_solar_optics_and_alternative_rulers(self):
        _, gamma = field_ppn()
        limb = eclipse.ppn_limb(gamma)
        self.assertEqual(limb, eclipse.schwarzschild_limb())
        self.assertEqual(eclipse.ppn_limb(0), limb / 2)
        self.assertEqual(eclipse.ppn_limb(-1), 0)
        self.assertAlmostEqual(eclipse.shift_arcsec(limb), 1.75119, places=4)
        self.assertEqual(eclipse.shift_arcsec(limb, 2), eclipse.shift_arcsec(limb) / 2)
        with self.assertRaises(ValueError):
            eclipse.shift_arcsec(limb, F(9, 10))

    def test_sobral_refit_from_both_plate_groups(self):
        readings = eclipse.sobral_refit()
        totals = eclipse.sobral_refit(published_totals=True)
        self.assertEqual((readings["eclipse_plates"], readings["comparison_exposures"], readings["stars"]),
                         (7, 7, 7))
        # Table II and the independently printed right sides disagree in RA.
        self.assertAlmostEqual(readings["ra_arcsec"], 2.1701, places=4)
        self.assertAlmostEqual(readings["dec_arcsec"], 1.9327, places=4)
        self.assertAlmostEqual(readings["limb_arcsec"], 2.0118, places=4)
        self.assertAlmostEqual(totals["ra_arcsec"], 2.06, delta=0.025)
        self.assertAlmostEqual(totals["dec_arcsec"], 1.94, delta=0.025)
        self.assertAlmostEqual(totals["limb_arcsec"], 1.98, delta=0.005)

    def test_limb_records_preserve_error_conventions_and_discordant_plates(self):
        report, = evaluate(case="solar-eclipse-deflection")
        points = {p["setting"]: p for p in report["comparison"]["points"]}
        self.assertEqual(len(points), 5)
        self.assertAlmostEqual(points["Sobral 4-inch"]["observed_se"], 0.17791, places=4)
        self.assertAlmostEqual(points["Príncipe"]["observed_se"], 0.44478, places=4)
        self.assertAlmostEqual(points["Casper Mountain"]["observed_se"], 1.752 * 0.034)
        self.assertAlmostEqual(points["Wallal 15-foot cameras"]["observed_se"], 0.16309, places=4)
        self.assertEqual(points["El Salto, Station 1"]["observed_se"], 0.239)
        self.assertLess(points["Sobral 4-inch"]["hajduch_minus_observed"], 0)
        self.assertGreater(points["Príncipe"]["hajduch_minus_observed"], 0)
        sensitivity = report["comparison"]["scale_sensitivity"]
        self.assertEqual([p["observed"] for p in sensitivity], [0.93, 1.52, 2.05])
        self.assertTrue(all(p["observed_se"] is None for p in sensitivity))
        self.assertAlmostEqual(sensitivity[0]["hajduch_minus_observed"], 0.8212, places=4)
        self.assertTrue(all(p["hajduch_minus_standard"] == 0 for p in [*points.values(), *sensitivity]))
        trial = records.limb_report(gamma=0)
        self.assertEqual((trial["status"], trial["standard"]["status"]), ("GAP", "PASS"))

    def test_repeated_star_reductions_and_independent_standard(self):
        report, = evaluate(case="solar-eclipse-star-shifts")
        points = report["comparison"]["points"]
        self.assertEqual(len(points), 40)
        self.assertEqual(len({p["star"] for p in points}), 20)
        for reduction in ("MaxIm DL", "Astrometrica"):
            subset = [p for p in points if p["reduction"] == reduction]
            self.assertEqual(len(subset), 20)
            self.assertTrue(all(p["observed_se"] is None for p in subset))
            close = next(p for p in subset if p["star"] == 19)
            self.assertEqual(close["impact_solar_radii"], 1.513)
            self.assertAlmostEqual(close["hajduch"] * 1.513, 1.7512, places=4)
            self.assertEqual(close["hajduch_minus_standard"], 0)
        trial = records.star_report(gamma=0)
        self.assertEqual((trial["status"], trial["standard"]["status"]), ("GAP", "PASS"))
