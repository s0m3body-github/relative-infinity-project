"""Integrity checks for the 260 new sectors and the signed research archive."""

import unittest
from fractions import Fraction
import numpy as np
from . import radial_summary as s, radial_next as probe, radial_cross as cross
from .data import sha

r, ROOT = s.r, s.ROOT


def read(name):
    return r.rec.read(ROOT / (name + ".json"))


class Archive(unittest.TestCase):
    def test_wave_sets(self):
        waves = set()
        for k in "AH":
            for job in r.w.tasks(
                [
                    k + s
                    for s in (
                        "-7-c-pivot",
                        "-7-c-rest",
                        "-1-c-pivot",
                        "-6-c-pivot",
                        "-7-a-pivot",
                        "-7-b-pivot",
                    )
                ]
            ):
                file = r.path(*job)
                z = r.wave(*job)
                self.assertEqual(len(z["labels"]), z["start"].shape[1])
                self.assertEqual(len(z["start"]), 2)
                waves.add(file)
            for tag in "gh":
                path = ROOT / "brain-next" / f"{k}-{tag}.npz"
                probe.read(path, k, tag)
                waves.add(path)
        for tag in ("HAA", "AHA", "AAH", "AHH", "HAH", "HHA"):
            (file,) = ROOT.glob(f"brain*-cross/{tag}.npz")
            cross.read(file, tag)
            waves.add(file)
        self.assertEqual(len(waves), 260)
        for path in waves:
            if path.parent.name == "local":
                continue
            entries = path.with_name("files.sha256").read_text().splitlines()
            self.assertIn(sha(path) + "  ./" + path.name, entries)

    def test_detections(self):
        ref = read("summary")
        self.assertEqual(ref["code"], sha(s.__file__))
        for k in "AH":
            for n in (0, 4, 7):
                doc, data = r.load(k, n)
                key = k + str(n)
                row = ref["full"][key]
                self.assertEqual(len(doc["inputs"]["files"]), 113)
                self.assertEqual(row["absolute"]["support"], "gap")
                self.assertLess(ref["bounds"][key], 1.0e-7)
                self.assertEqual(row["adjusted"], 20)
                self.assertEqual(row["native"], key != "H0")
                for i in [8, 14, 15]:
                    self.assertLessEqual(abs(row["rows"][str(i)][1]), 1.0)
                if n == 7:
                    self.assertEqual(row["missed"], [0, 34, 65] if k == "A" else [61])
                    self.assertEqual(len(ref["forecasts"][key]), 7)
                    t = read("probe")["tests"][k]
                    self.assertAlmostEqual(t["7"]["ratio"], row["R40"], places=10)
                    self.assertLess(read("factor")["tests"][k * 3]["error"], 1.0e-9)
            self.assertGreater(min(ref["subsets"][k + "6"]["levels"]), 0)
            self.assertLess(min(ref["subsets"][k + "7"]["levels"]), 0)
            self.assertEqual(ref["subsets"][k + "7"]["positive"], 25)
            self.assertEqual(ref["subsets"][k + "7"]["g"], 30)
            self.assertEqual(len(ref["offsets"][k]), 6)
        self.assertAlmostEqual(ref["full"]["H7"]["R40"], 0.47014899135, places=10)
        self.assertLess(
            max(v["error"] for v in read("resolve")["tests"].values()), 1.0e-10
        )

    def test_bounds(self):
        for k in ["H4", "H7"]:
            self.assertGreater(read("linked-" + k)["lower"], 0.0)
            self.assertGreater(read("aperture-" + k)["detector"]["uniform"], 0.464)
            for key, scope in read("shared-" + k)["tests"].items():
                for end in ("point", "slope", "free", "each"):
                    t = scope[end]
                    self.assertLessEqual(
                        Fraction(t["lower"]), -Fraction(t["proof"]["maximum"])
                    )
                    self.assertEqual(t["proof"]["columns"], 182069)
                    self.assertEqual(
                        t["lower"] > 0,
                        end in ("point", "slope") and (k == "H4" or key == "others"),
                    )
                    self.assertFalse(any("/105:" in label for label, w in t["dual"]))
        for key, scope in read("weights")["tests"].items():
            self.assertGreater(Fraction(scope["feasible"]["least"]), 0)
            self.assertEqual(len(scope["results"]), 6)
            self.assertEqual(
                scope["results"]["gap-lower"]["bound"] > 0, key != "nominal"
            )
        for doc in ("transfer", "replacement"):
            tests = read(doc)["tests"]
            self.assertGreaterEqual(len(tests), 2 if doc == "transfer" else 7)
            for key, test in tests.items():
                with self.subTest(key=key):
                    if "trial" in test:
                        self.assertGreater(Fraction(test["exact"]["least"]), 0)
                        self.assertAlmostEqual(sum(x for i, x in test["trial"]), 1.0)
                        self.assertEqual(test["exact"]["count"], test["count"])
                    else:
                        self.assertLess(Fraction(test["exact"]["maximum"]), 0)
                        self.assertEqual(
                            test["exact"]["columns"], 182069 - len(test["omit"])
                        )
