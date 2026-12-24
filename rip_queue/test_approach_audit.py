"""Finite energy mixtures and reserved hydrogen predictions."""

import json
import unittest
from fractions import Fraction

from . import approach_audit as audit


class EnergyGrid(unittest.TestCase):
    def test_exact_parabola_and_positive_denominators(self):
        # The lower-edge differences are 1, -3 and -7 at 0, -2 and 2.
        pairs = {-2: (1, 8), 0: (2, 2), 2: (1, 16)}
        c, a, b = audit.envelope(pairs, Fraction(1, 2))
        self.assertEqual((c, a, b), (1, -1, Fraction(3, 2)))
        self.assertEqual(c / b, Fraction(2, 3))
        with self.assertRaises(ValueError):
            audit.envelope({**pairs, 1: (1, 0)}, Fraction(1, 2))

    def test_failure_between_endpoints(self):
        # Endpoint interpolation alone would incorrectly exclude a central mixture.
        with self.assertRaises(ValueError):
            audit.envelope(
                {-2: (1, 6), 0: (3, 2), 2: (1, 6), 1: (3, 2)}, Fraction(1, 2)
            )

    def test_replay_archived_grid(self):
        result = json.loads(audit.REPORT.read_bytes())
        for key, limit in (("37", 9.11), ("38", 9.16)):
            trial = result["mixtures"][key]
            self.assertEqual(len(trial["grid"]), 11)
            c, a, b = audit.envelope(
                {int(d): r["forward"] for d, r in trial["grid"].items()},
                Fraction(413, 1000),
            )
            self.assertLess(c / b, Fraction(str(limit)) ** 2)
            self.assertGreater(c / b, 81)
            self.assertLess(c / b + (a / (2 * b)) ** 2, Fraction("12.74") ** 2)
            for record in trial["grid"].values():
                for counts in record["backward"].values():
                    s, p = map(Fraction, counts)
                    self.assertGreater(p, 0)
                    self.assertLess(Fraction("1.92"), s / p)
                    self.assertLess(s / p, Fraction("2.42"))
            self.assertEqual(trial["witness_passes"], [64, 64])
            self.assertEqual(trial["passes"]["10"], [64, 64])
            self.assertEqual(trial["passes"]["25"], [63, 63])
            self.assertLess(
                result["panels"]["34-0.025"]["samples"][key]["predictions"][96], 0.413
            )
            self.assertLess(
                result["panels"]["36-0.025"]["samples"][key]["predictions"][67], 1.76
            )
            self.assertEqual(len(result["peaks"][key]), 18)
            self.assertGreater(
                min(min(p["margin"]) for p in result["peaks"][key].values()), 0.0079
            )


class CompletedExperiments(unittest.TestCase):
    def test_reserved_spin_and_excitation_controls(self):
        interior = json.loads(audit.REPORT.read_bytes())["interior"]
        self.assertEqual(len(interior["beams"]), 34)
        for n in ("34", "36"):
            scores = interior["beams"][n + "-54.4"]["scores"]
            self.assertEqual(len(scores), 13)
            for s in scores.values():
                self.assertLess(s["prediction"][68], 1.92)
                self.assertEqual(s["third"]["passes"], 20 if n == "34" else 19)
            for e in ("57", "77", "107", "147", "197"):
                readings = interior["beams"][n + "-" + e]["scores"]
                f = readings["core-dipole"]
                self.assertLess(max(abs(f["rev"]), abs(f["combined"])), 2)
                for field in ("rev", "combined"):
                    self.assertEqual(
                        abs(f[field]) < abs(readings["bare"][field]), e != "147"
                    )
            fit = interior["beams"][n + "-100"]["scores"]["core-dipole"]
            self.assertLess(max(map(abs, fit["signed"][:25])), 1)
        self.assertGreater(
            interior["beams"]["34-50"]["scores"]["core-dipole"]["signed"][23], 1
        )

    def test_strict_gate_and_retrospective_selection(self):
        runs = json.loads(
            audit.REPORT.with_name("hydrogen-withheld-audit.json").read_bytes()
        )
        self.assertEqual(len(runs["groups"]), 160)
        self.assertEqual(sum(len(g) - 1 for g in runs["groups"].values()), 768)
        self.assertTrue(all(r["complete"] for r in runs["scores"]))
        self.assertEqual(sum(r["proposals"] for r in runs["scores"]), 10_211_033_088)
        self.assertEqual(sum(r["finalists"] for r in runs["scores"]), 10_048)
        self.assertEqual(sum(r["priority_pass"] for r in runs["scores"]), 1269)
        self.assertEqual(sum(r["eligible"] for r in runs["scores"]), 0)
        self.assertEqual(len(runs["diagnostics"]), 17)
        chosen = [f for f in runs["diagnostics"] if f["additional_checks"]]
        self.assertEqual(len(chosen), 5)
        for entry in chosen:
            for n in ("34", "36", "radial", "angular"):
                f = entry["scores"][n + "-54.4"]
                self.assertTrue(all(x["passes"] for x in f["held"]))
                self.assertLess(f["priority"], 19)
                for r in entry["controls"][n]:
                    self.assertLess(r["prediction"], r["lower"])
                    self.assertLessEqual(r["lower"], r["reference"])
                    self.assertLessEqual(r["reference"], r["upper"])
                self.assertEqual(entry["scores"][n + "-50"]["within"], 28)
            for n in ("34", "36"):
                self.assertEqual(entry["counts100"][n], 25)
                self.assertLess(entry["scores"][n + "-16.5"]["priority"], 25)
            self.assertFalse(entry["scores"]["12-54.4"]["held"][-1]["passes"])

    def test_pooled_shape_exclusion(self):
        record = json.loads(
            audit.REPORT.with_name("hydrogen-withheld-audit.json").read_bytes()
        )
        self.assertEqual(sum(r["both_counts"] for r in record["scores"]), 6943)
        self.assertEqual(sum(r["full_williams_34"] for r in record["scores"]), 0)
        pool = record["pooled"]
        self.assertEqual(len(pool), 77)
        self.assertEqual(len({tuple(w["trial"]["strengths"]) for w in pool}), 58)
        self.assertEqual(sum(w["all_five"] for w in pool), 72)
        r30, r70 = (record["rows"][i] for i in (60, 63))
        self.assertEqual(
            [(r["angle"], r["channel"]) for r in (r30, r70)],
            [(30, "s_over_p"), (70, "s_over_p")],
        )
        low = r70["data"]["lower"] / r30["data"]["upper"]
        high = r70["data"]["upper"] / r30["data"]["lower"]
        self.assertGreater(low, 3.5135)
        self.assertLess(low, r70["reference"] / r30["reference"])
        self.assertLess(r70["reference"] / r30["reference"], high)
        for w in pool:
            for n in ("34", "36", "radial", "angular"):
                data = w["predictions"][n]
                self.assertLess(data[0], 7.35)
                self.assertLess(data[19], 0.136)
                self.assertGreater(data[60], 0)
                self.assertLess(data[63] / data[60], 3.365)
                self.assertFalse(1.54 <= data[66] <= 2.02)
                self.assertLessEqual(1.92, data[68])
                self.assertLessEqual(data[68], 2.42)

    def test_interior_changes_with_arbitrary_low_waves(self):
        from . import approach_bounds as bounds

        record = json.loads(audit.REPORT.read_bytes())
        high = record["interior_bounds"]
        self.assertEqual(len(high), 39)
        self.assertEqual(
            bounds.requirements(record["interior"]["measurements"]["54.4"]),
            (
                Fraction("1.05315"),
                Fraction("0.413") * Fraction("0.0098") / Fraction("0.00416"),
            ),
        )
        for k, r in high.items():
            self.assertEqual(len(r["allowances"]), 3)
            self.assertLess(r["detector_error"], 1e-9)
            self.assertLess(r["flux_defect"], 1e-10)
            checked = bounds.verify(
                r["detector"],
                record["williams"],
                record["interior"]["measurements"]["54.4"],
            )
            self.assertEqual(checked, r["allowances"], k)

    def test_derived_count_bands_require_both_calibrations(self):
        from . import approach_bounds as bounds

        record = json.loads(audit.REPORT.read_bytes())
        rows = record["interior"]["measurements"]["54.4"]
        at60, at80 = bounds.product_bands(rows)
        self.assertEqual(at60["angle"], 60)
        self.assertEqual(at60["data"]["upper"], 0.0126048)
        self.assertEqual(at80["angle"], 80)
        self.assertEqual(at80["data"]["lower"], 0.0034425)
        for i in (98, 100, 105):
            with self.assertRaises(ValueError):
                list(
                    bounds.product_bands(
                        rows[:i] + [dict(rows[i], priority=False)] + rows[i + 1 :]
                    )
                )
