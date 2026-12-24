"""Fixed hydrogen exclusions and measured controls, independent of any optimizer."""

import json
import unittest
from fractions import Fraction
import numpy as np
from . import packet_exact as pe, two_joint as tj

ROOT = tj.ROOT
ROWS = tj.st.h.km.ROWS


def tests(name):
    return json.loads((ROOT / (name + ".json")).read_bytes())["tests"]


class Results(unittest.TestCase):
    def test_shared_sixty_degree_yield(self):
        p, h = ROWS[25], ROWS[98]
        self.assertEqual((p["angle"], p["channel"]), (60, "two_p"))
        self.assertEqual((h["angle"], h["channel"]), (60, "p_over_Q"))
        self.assertTrue(p["priority"] and h["priority"])
        floor = p["lower"] / h["upper"]
        self.assertAlmostEqual(floor, 0.0098 / 0.00416)
        evidence = tj.st.h.adjudication.evidence()
        self.assertGreater(floor, evidence["intervals"]["james"][1])
        self.assertLess(floor, evidence["intervals"]["williams"][0])
        for k in tj.scan.NAMES:
            with np.load(ROOT / "nominal" / (k + ".npz")) as f:
                y = f["counts"]
                np.testing.assert_array_equal(y[:, 25, 0], y[:, 98, 0])
                np.testing.assert_array_equal(y[:, 105, 0], y[:, 98, 1])

    def test_angular_margins_bound_absolute_yield(self):
        bounds = tests("bounds")
        for n, limits in [("34", (6.211, 5.832)), ("36", (6.343, 6.002))]:
            with np.load(ROOT / "nominal" / (n + ".npz")) as f:
                y = f["counts"]
            self.assertEqual(y.shape, (36906, 106, 2))
            for j, target in zip((0, 13), limits, strict=True):
                t = bounds[n + "-all-ratios-" + str(j)]
                self.assertLess(float(Fraction(t["exact"])), target)
                self.assertLess(target, ROWS[j]["lower"])
                v = pe.Q * pe.pair(y[:, j], target, "lower")
                for label, weight in t["dual"]:
                    loc, side = label.split(":")
                    atom, idx = loc.split("/")
                    self.assertEqual(atom, n)
                    i = int(idx)
                    self.assertIn(ROWS[i]["channel"], ("s_over_p", "p_over_Q"))
                    self.assertTrue(ROWS[i]["priority"])
                    self.assertGreater(weight, 0)
                    v += pe.integer(weight) * pe.pair(y[:, i], ROWS[i][side], side)
                self.assertLess(max(v), 0)

    def test_signed_controls(self):
        for name, result in tests("confirm").items():
            self.assertEqual(
                result["passed"], dict(nominal=384, third=40, high=154, low=84, spin=32)
            )
            self.assertLessEqual(result["scale"], 1.25)
            self.assertGreater(result["scale"], 1.2499)
            scores = result["scores"]
            for k in tj.scan.NAMES:
                t = scores[k]
                self.assertEqual(t["merged"], 64)
                self.assertEqual(len(t["prediction"]), 106)
                for i in [15, 46, 68, 96, 98, 99, 102]:
                    self.assertTrue(
                        ROWS[i]["lower"] <= t["prediction"][i] <= ROWS[i]["upper"]
                    )
                if name == "williams":
                    self.assertEqual(t["absolute"]["support"], "williams")
            if name == "merged":
                self.assertEqual(scores["34-p2"]["absolute"]["support"], "gap")
            for n in ("34", "36"):
                beams = result["results"]["beams"]
                self.assertEqual(beams[n + "-100"]["training_passes"], 25)
                self.assertEqual(beams[n + "-50"]["priority"]["passes"], 28)
                self.assertEqual(
                    sum(abs(v) <= 1 for v in beams[n + "-16.5"]["signed"][:21]), 17
                )
                for width in ("0.01", "0.025"):
                    self.assertLess(
                        result["results"]["widths"][n + "-" + width]["merged"][
                            "merged"
                        ],
                        64,
                    )
