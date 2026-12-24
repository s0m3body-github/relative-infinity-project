import json
from math import fsum
from pathlib import Path
import unittest
from rip_queue.science import interference


class Contributions(unittest.TestCase):
    def test_destructive_interference_is_retained(self):
        result = interference({"first": 1 + 1j, "second": -1j}, 0.5)
        self.assertAlmostEqual(result["cross"]["first / second"], -1)
        self.assertAlmostEqual(result["total"], 0.5)

    def test_brain_bands_recover_original_detectors_and_signed_crossing(self):
        study = (
            Path(__file__).resolve().parents[1]
            / "quantum/electron_current/collision_light/response/distorted_return/data"
        )
        frozen = json.loads((study / "matrix-diagnostic.json").read_bytes())
        targets = json.loads((study / "williams-bands.json").read_bytes())["targets"]
        self.assertEqual(set(targets), {"34", "36"})
        for n, r in targets.items():
            contributions = list(r["contributions"].values())
            self.assertEqual(len(contributions), 6)
            total = fsum(
                fsum(p["diagonal"].values()) + fsum(p["cross"].values())
                for p in contributions
            )
            self.assertAlmostEqual(
                total, frozen[n]["original"]["100"]["excitation"], places=10
            )
            through_four = fsum(
                p["diagonal"]["Born"]
                + p["diagonal"]["J 0–4"]
                + p["cross"]["Born / J 0–4"]
                for p in contributions
            )
            through_sixteen = through_four + fsum(
                p["diagonal"]["J 5–16"]
                + p["cross"]["Born / J 5–16"]
                + p["cross"]["J 0–4 / J 5–16"]
                for p in contributions
            )
            self.assertLessEqual(abs(through_four - r["observed"]), r["printed_two_sd"])
            self.assertLess(through_sixteen, r["observed"] - r["printed_two_sd"])
            self.assertLess(total, r["observed"] - r["printed_two_sd"])
            self.assertLessEqual(abs(r["reference_residual"]), r["printed_two_sd"])
