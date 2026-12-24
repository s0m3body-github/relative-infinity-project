"""Supply, signed detector and conditional beam mixing regression tests."""

import unittest
import numpy as np
from . import approach_score as study
from . import approach_pole as pole


class Score(unittest.TestCase):
    def test_population_mixes_counts_first(self):
        # The two sub-beams have ratios 1 and 3. Their joint ratio is 2.5.
        self.assertAlmostEqual(
            study.mixed_ratio([(1.0, 1.0), (9.0, 3.0)], [0.5, 0.5]), 2.5
        )
        with self.assertRaises(ValueError):
            study.mixed_ratio([(1.0, 1.0), (9.0, 3.0)], [-1.0, 2.0])

    def test_incident_budget_holds_elastic_fixed(self):
        base = np.array([[0.9, 0.1, 0.0, 0.0], [0.6, 0.2, 0.3, 0.2]])
        dz = np.array([[0.4j, 0.0, 0.0], [0.1, 0.0, 0.1]])
        room = study.supply(base, dz)
        self.assertAlmostEqual(room[0], 0.02)
        self.assertAlmostEqual(room[1], 0.37)

    def test_opposite_phases_are_required_by_the_selected_examples(self):
        rec = study.record()
        for case in rec["examples"]:
            self.assertLess(case["low"][2], 0)
            self.assertGreater(case["low"][3], 0)
            law = pole.Occupation(
                np.array(case["low"][:2]) + 1j * np.array(case["low"][2:]),
                case["power"],
                0.4,
            )
            for key, score in case["beams"].items():
                n, e = key.split("-")
                if n in ("34", "36"):
                    self.assertGreaterEqual(score["min_margin"], 0)
                    self.assertEqual(
                        score["priority"]["passes"], score["priority"]["total"]
                    )
                    self.assertLessEqual(score["priority"]["worst"], 1)
                self.assertEqual(len(score["signed"]), len(score["predictions"]))
            for n in ("34", "36"):
                self.assertEqual(case["third"][n]["passes"], 20)
                self.assertGreater(case["anchor"][n]["james_signed"], 1)
                self.assertEqual(case["beams"][n + "-54.4"]["priority"]["passes"], 64)
                self.assertAlmostEqual(
                    case["mix"][n][0]["ratio140"],
                    case["beams"][n + "-54.4"]["predictions"][68],
                )
                for e in (57, 77, 107, 147, 197):
                    r = case["spin"][n + "-" + str(e)]
                    self.assertLessEqual(max(abs(r[k]) for k in ("rev", "combined")), 2)
            np.testing.assert_allclose(law(54.4), [1.0, 1.0])

    def test_symmetric_beam_zero_offset(self):
        for case in study.record()["examples"]:
            for n in ("34", "36"):
                r = case["mix"][n][0]
                self.assertEqual(r["passes"], 64)
                self.assertEqual(r["lost"], [])
                self.assertAlmostEqual(
                    r["worst"], case["beams"][n + "-54.4"]["priority"]["worst"]
                )

    def test_gaussian_width_is_full_width(self):
        for width in (0.02, 0.1, 0.25):
            e, w = study.gaussian(width, 32)
            self.assertAlmostEqual(sum(w), 1)
            self.assertAlmostEqual(e @ w, 54.4)
            self.assertAlmostEqual(((e - 54.4) ** 2) @ w, width**2 / (8 * np.log(2.0)))

    def test_interior_peak_excludes_both_pole_examples(self):
        for case in study.record()["examples"]:
            (pole_case,) = [r for r in case["poles"] if "beams" in r]
            for n in ("34", "36"):
                key = f"n{n}-54.51-j8.npz"
                self.assertLess(pole_case["peak"][key]["margin"][0], -0.006)
                self.assertGreater(min(case["peak"][key]["margin"]), 0.008)
                self.assertLess(case["peak"][key]["defect"], 1.0e-10)
                self.assertEqual(case["mix"][n][2]["passes"], 63)
                self.assertEqual(case["mix"][n][2]["lost"], [96 if n == "34" else 67])
                self.assertLess(
                    max(v.get("order_change", 0) for v in case["mix"][n]), 1.0e-9
                )
                self.assertEqual(
                    sum(abs(v) <= 1 for v in case["beams"][n + "-100"]["signed"][:25]),
                    25 if case["index"] == 37 else 24,
                )

    def test_certificate_inventory(self):
        proofs = study.record()["proofs"]
        low = proofs["beams"]["16.5"]
        self.assertEqual(len(low), 60)
        self.assertEqual(
            [i for i, r in enumerate(low) if "spin" not in r["excluded"]], [37, 38]
        )
        self.assertTrue(
            all(
                "common" in r["detector_only"] and "shell" in r["excluded"] for r in low
            )
        )
        for r in low:
            for proof in r["excluded"].values():
                self.assertGreater(proof["margin"], 0)
                self.assertGreater(min(proof["weights"].values()), 0)

    def test_calibration_and_smaller_target_regression(self):
        import json

        a = json.loads(
            study.OUT.with_name("hydrogen-approach-interior.json").read_bytes()
        )
        self.assertEqual(a["training_target"], 34)
        for rule, fit in a["calibrations"].items():
            if rule == "bare":
                continue
            r = a["beams"]["34-100"]["scores"][rule]
            self.assertAlmostEqual(
                np.mean((2 * np.array(r["signed"][:25])) ** 2) ** 0.5, fit["rms_bars"]
            )
        self.assertTrue(
            all(
                v["flux_defect"] < 1e-10
                for b in a["beams"].values()
                for v in b["scores"].values()
            )
        )
        control = a["beams"]["12-50"]["scores"]
        self.assertEqual(control["bare"]["priority"]["passes"], 28)
        self.assertEqual(control["core-dipole"]["priority"]["passes"], 27)
        self.assertEqual(
            a["beams"]["12-54.4"]["scores"]["core-dipole"]["priority"]["passes"], 39
        )
        self.assertAlmostEqual(
            a["beams"]["34-57"]["scores"]["core-dipole"]["asymmetry"],
            0.24009208,
            places=7,
        )
