"""Reproduce the bounds and the independent higher-level data, with no cluster."""

import json
import unittest
from . import relative_receipt as receipt


class Receipt(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.d = json.loads(receipt.OUT.read_bytes())

    def test_baseline_and_conditional_exclusion(self):
        self.assertEqual(len(self.d["kinetic"]["cases"]), 120)
        self.assertEqual(len(self.d["kinetic"]["repeats"]), 4)
        limit = self.d["kinetic"]["mixture"][-1]["total_bound"]
        self.assertLess(limit, 0.097)
        for atom, score in self.d["bare"].items():
            self.assertLess(score["p20"], 0.749)
            self.assertLess((score["p20"] ** 0.5 + limit) ** 2, 0.97293)

    def test_resolved_cases(self):
        self.assertEqual(self.d["inverse"]["trials"], 3200)
        self.assertEqual(self.d["donors"]["trials"], 1536)
        for name in [
            "bound-both",
            "third-both",
            "ion-both",
            "other-both",
            "other-triplet",
        ]:
            panel = self.d["donors"]["panels"][name]
            for a, r in panel["scores"].items():
                self.assertEqual(r["priority"]["passes"], 64)
                self.assertLess(r["defect"], 2e-10)
                self.assertLess(r["cost"]["unitarity_defect"], 1e-10)
                self.assertLess(r["cost"]["max_depletion"], panel["smallest_fraction"])
                self.assertGreater(r["james_signed"], 1)
                self.assertGreater(r["ratio"], 99.2788)
                self.assertLess(r["ratio"], 123.989)
                signed = [
                    receipt.sign(row, p)
                    for row, p in zip(
                        self.d["observations"], r["predictions"], strict=True
                    )
                ]
                self.assertLess(
                    max(abs(v - w) for v, w in zip(signed, r["signed"], strict=True)),
                    1e-10,
                )

    def test_third_shell_cost(self):
        z = self.d["third_shell"]
        self.assertEqual(z["34"]["bare"]["passes"], 20)
        self.assertEqual(z["36"]["bare"]["passes"], 19)
        for atom in ("34", "36"):
            self.assertEqual(
                z[atom]["bare"]["prediction"], z[atom]["ion-both"]["prediction"]
            )
            self.assertLess(z[atom]["third-both"]["passes"], 19)

    def test_nominal_joint_and_unselected_transfer(self):
        z = self.d["selection"]
        self.assertEqual(z["replayed"], 397)
        self.assertEqual(z["nominal"], 60)
        self.assertEqual(z["selected"]["mode"], "triplet")
        for atom in ("34", "36"):
            self.assertEqual(z["scores"][atom]["priority"]["passes"], 64)
            self.assertEqual(z["third"][atom]["passes"], 20)
            self.assertLess(z["scores"][atom]["cost"]["column_defect"], 1e-10)
            self.assertGreater(z["scores"][atom]["cost"]["net_cost"], 0)
            self.assertGreater(z["scores"][atom]["james_signed"], 1)
            for beam in ("50", "54"):
                t = z["transfer"][atom + "-" + beam]
                self.assertEqual(t["attempts"], 60)
                self.assertLessEqual(t["joint"], t["feasible"])

    def test_spin_forecast_is_for_a_separate_monochromatic_beam(self):
        from quantum.electron_current.collision_light.response.distorted_return.spin import (
            asymmetry,
        )

        z = self.d["selection"]
        for atom in ("34", "36"):
            model = z["ionization"][atom]
            self.assertEqual(len(model["forecasts"]), 60)
            for row in model["forecasts"]:
                s, t = row["completed"][0:2]
                self.assertAlmostEqual(row["completed"][2], asymmetry(s, t))
                if row["mode"] == "singlet":
                    self.assertAlmostEqual(t, model["bare"]["completed"][1])
                if row["mode"] == "triplet":
                    self.assertAlmostEqual(s, model["bare"]["completed"][0])
            self.assertEqual(model["last"], 112)

    def test_constant_column_fletcher_replay(self):
        z = self.d["selection"]["fletcher"]
        self.assertEqual(len(z["runs"]), 17)
        for key, row in z["runs"].items():
            self.assertLess(row["bare_defect"], 1e-10)
            self.assertEqual(len(row["predictions"]), 60)
        self.assertEqual(len(z["bracket"]), 60)
        self.assertEqual(len(z["data"]), 5)
        self.assertEqual(z["data"]["57"]["beam_fwhm_eV"], 3.2)

    def test_spin_rejection_and_failure_to_transfer(self):
        z = self.d["selection"]
        fle = z["fletcher"]
        self.assertEqual(len(fle["passing"]), 14)
        self.assertEqual(fle["unique"], 13)
        self.assertEqual(z["unique"], 57)
        for i in fle["passing"]:
            self.assertIn(
                z["ionization"]["34"]["forecasts"][i]["mode"], ("both", "above2")
            )
            for atom in ("34", "36"):
                for e in fle["data"]:
                    p = fle["runs"][atom + "-" + e]["predictions"][i]
                    self.assertLessEqual(max(abs(p["rev"]), abs(p["combined"])), 2)
        self.assertGreater(fle["bracket"][0]["low"], 0.278)
        self.assertGreater(fle["runs"]["34-57"]["predictions"][0]["rev"], 5)
        for energy in ("54", "50", "100"):
            first, second = [z["transfer"][a + "-" + energy] for a in ("34", "36")]
            self.assertFalse(
                any(
                    i == first["total"] and j == second["total"]
                    for i, j in zip(first["counts"], second["counts"], strict=True)
                )
            )
