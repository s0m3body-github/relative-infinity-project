"""Both full replacement fits retain the gaps and the adverse four-g control."""

import unittest
from . import radial_direct as d


class Direct(unittest.TestCase):
    def test_exact(self):
        y = d.r.rec.read(d.ROOT / "native.json")
        for key, t in y["tests"].items():
            self.assertEqual(t["exact"]["count"], 2054)
            self.assertEqual(len(t["native"]), 6)
            self.assertEqual(d.trial(t)["level"], t["level"])
            self.assertEqual(
                [k for k, v in t["native"].items() if not v["inside"]],
                ["atom-H"] if key == "converted" else [],
            )
        with self.assertRaises(ValueError):
            d.trial(dict(trial=[(2, 0.5), (2, 0.5)], level=1.0))

    def test_transfer(self):
        y = d.r.rec.read(d.ROOT / "direct.json")
        for k, t in y["tests"].items():
            for tag, v in t["tests"].items():
                if k[1] != "4":
                    self.assertEqual(v["missed"], [])
                    self.assertEqual(v["third"]["adjusted"]["passes"], 20)
                if k == "H0":
                    self.assertEqual(
                        v["third"]["prediction"][17] <= 0.05311800961401176,
                        tag.startswith("both/"),
                    )
        self.assertIn(61, y["tests"]["H4"]["tests"]["converted/0.0"]["missed"])
        self.assertLess(y["error"], 1e-9)
