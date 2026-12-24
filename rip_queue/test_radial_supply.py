from pathlib import Path
import json
import unittest
from . import radial_supply as supply
from quantum.electron_current.collision_light.response.material_channels import model


class Supply(unittest.TestCase):
    def test_supply_cap_dominates_every_chosen_rotation(self):
        rows = json.loads(
            Path("repo/continuity/hydrogen-radial-supply.json").read_bytes()
        )
        for n, v in rows["targets"].items():
            for kind in ("bare", "all", "expanded"):
                for r in v["orders"].values():
                    self.assertLessEqual(r[kind]["total"], r["upper"] + 1e-10)
                    self.assertLess(r[kind]["two_p"], 2.55)
                self.assertLess(v["defect"][kind], 1e-8)
            for r in v["orders"].values():
                self.assertLess(r["tail20"], 1e-5)
                self.assertGreater(r["minimum_s"], 0.00584)
                self.assertLess(r["upper"] + 1e-7, 2.55 + r["minimum_s"])
        self.assertGreater(rows["targets"]["36"]["orders"]["224"]["upper"], 2.55)
        self.assertEqual(rows["angular_sha256"], supply.sha(supply.REPORT))

    def test_old_unseeded_targets_remain_distinct(self):
        for n, expected in ((34, 2.48498319993), (36, 2.54859218746)):
            original = model.collision(n)
            _, upper = supply.counts(original, supply.project(original, 224))
            self.assertAlmostEqual(upper, expected, places=7)
