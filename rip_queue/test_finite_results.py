"""Reproduce the finite-width decisions from immutable numerical results."""

import json
import unittest
from . import finite_joint as fj
from .data import sha

ROOT = fj.ROOT


def read(key):
    return json.loads((ROOT / (key + ".json")).read_bytes())


class Detector(unittest.TestCase):
    def test_reserved_transfers(self):
        r = read("replay")
        self.assertEqual(r["source"], sha(ROOT / "transfer.json"))
        self.assertLess(max(r["checks"].values()), 1.0e-10)
        for k in ("finite/free/both", "all/free/both"):
            t = read("transfer")["tests"][k]
            self.assertEqual(
                t["passed"],
                dict(center=384, third=40, high=154, low=84, spin=32, fold=256),
            )
            self.assertLess(t["level"], 1.25)
            for atom in fj.tj.scan.NAMES:
                scores = t["scores"][atom]
                self.assertEqual(len(scores["signed"]), 106)
                self.assertLessEqual(abs(scores["signed"][15]), 1.0)
                self.assertEqual(
                    scores["absolute"]["support"],
                    "gap" if atom.startswith("34") else "williams",
                )
            for n in ("34", "36"):
                f = r["tests"][k]["fresh"][n + "-base-54.3943"]
                self.assertLess(f["signed"][63], -1.0)
                self.assertEqual(fj.tj.st.h.km.ROWS[63]["channel"], "s_over_p")
                self.assertLess(r["tests"][k]["folds"][n + "-0.05"]["merged"], 64)
                self.assertEqual(t["scores"][n + "-50"]["missed"], [])
                self.assertEqual(len(t["scores"][n + "-16.5"]["signed"]), 37)
            self.assertEqual(len(t["scores"]["spin"]["signed"]), 32)
            self.assertEqual(t["scores"]["spin-alt"]["missed"], [])

    def test_paired_folds_and_recalibration(self):
        effect = read("effect")["tests"]
        t = read("transfer")["tests"]
        for width in ("full", "slow"):
            case = t["williams/" + width + "/both"]
            for key, score in effect[width + "/trained/both"].items():
                a, b = score["prediction"], case["scores"][key]["prediction"]
                self.assertLess(
                    max(abs(v - w) for v, w in zip(a, b, strict=True)), 1.0e-9
                )
        self.assertEqual(t["williams/point/both"]["nominal"], 694)
        self.assertEqual(t["williams/full/both"]["nominal"], 613)
        self.assertEqual(t["williams/slow/both"]["nominal"], 620)

    def test_calibration_and_support(self):
        r = read("recheck")
        self.assertEqual(r["source"], sha(ROOT / "joint.json"))
        self.assertEqual(r["solver"], sha(fj.__file__))
        self.assertEqual(len(r["tests"]), 10)
        for name, t in r["tests"].items():
            low = t["integer"]["minimum_lower"]
            self.assertAlmostEqual(low, t["solve"]["estimate"], places=7)
            if name in {
                "full/free/nominal",
                "slow/free/nominal",
                "point/area/nominal",
                "point/envelope/nominal",
                "all/original/both",
                "all/envelope/both",
            }:
                self.assertGreater(low, 1.25)
            else:
                self.assertLess(low, 1.25)
            self.assertFalse(any("/105:" in k for k, w in t["integer"]["dual"]))

    def test_radial_methods(self):
        for r in read("radial")["tests"]:
            for name in ("full", "slow"):
                t = r[name]
                self.assertLess(abs(t["q"] - t["refined"]), 1.0e-10)
                self.assertLess(abs(t["q"] - t["integrated"]), 1.0e-8)

    def test_absolute_limits_and_direct_replay(self):
        t = read("absolute")["tests"]
        self.assertLess(t["finite/34-p2"]["bound"], 2.55)
        self.assertGreater(t["all/34-p2"]["bound"], 2.55)
        w = "williams/direct/both"
        tr = read("williams/transfer")["tests"][w]
        self.assertEqual(sum(tr["passed"].values()), 950)
        for k in [*fj.tj.FOLDS, *fj.tj.scan.NAMES]:
            self.assertEqual(tr["scores"][k]["original"], 64)
            self.assertEqual(tr["scores"][k]["absolute"]["support"], "williams")
        r = read("williams/replay")
        self.assertEqual(r["source"], sha(ROOT / "williams/transfer.json"))
        self.assertLess(max(r["checks"].values()), 1.0e-10)
        self.assertEqual(len(r["reports"]), 24)
        self.assertEqual(
            sum(v["original"] == 64 for v in r["tests"][w]["fresh"].values()), 2
        )
        for n in ("34", "36"):
            self.assertEqual(
                sum(abs(v) <= 2 for v in tr["scores"][n]["third"]["original"]), 14
            )

    def test_probability_costs_and_minimum_scale(self):
        t = read("bias")["tests"]
        for k, lo in (("both", 0.07594), ("short", 0.00536), ("long", 0.00317)):
            self.assertGreater(t[k]["lower"], lo)
            self.assertAlmostEqual(t[k]["lower"], t[k]["estimate"], places=8)
        r = read("paths")["tests"]
        self.assertGreater(r["all/williams"]["scale"]["lower"], 1.23238)
        for k, v in r.items():
            self.assertLess(v["scale"]["estimate"], 1.25)
            self.assertEqual(v["both"]["estimate"], 0.0)
            self.assertFalse(any(i in (3, 11) for i, w in v["both"]["trial"]))

    def test_substitute_only_one_phase(self):
        r = read("sector")
        self.assertEqual(
            r["sources"], [sha(ROOT / k / "replay.json") for k in ("", "williams")]
        )
        self.assertEqual(len(r["late"]), 2)
        for n in ("34", "36"):
            t = r["tests"][n + "-base-54.3943"]["finite/free/both"]
            a = t["3"]["substitutions"]["13"]
            b = t["11"]["substitutions"]["12"]
            self.assertLess(abs(a["signed"][63]), 1.0)
            self.assertEqual(a["signed"][68] > 1.0, n == "36")
            self.assertLess(a["signed"][65], -1.0)
            self.assertLess(abs(b["signed"][65]), 1.0)
            self.assertLess(b["signed"][63], -1.0)
            self.assertLess(a["merged"], 64)

    def test_remove_both_paths(self):
        r = read("without/replay")
        self.assertEqual(r["source"], sha(ROOT / "without/transfer.json"))
        self.assertLess(max(r["checks"].values()), 1.0e-10)
        for k, t in read("without/transfer")["tests"].items():
            self.assertEqual(sum(t["passed"].values()), 950)
            self.assertFalse(any(i in (3, 11) for i, w in t["mix"]))
            measurements = {
                **r["tests"][k]["fresh"],
                **read("without/late")["tests"][k],
            }
            self.assertEqual(len(measurements), 26)
            self.assertLess(min(v["merged"] for v in measurements.values()), 64)

    def test_expanded_drift(self):
        r = read("without/expansion")
        self.assertEqual(
            r["sources"],
            [
                sha(ROOT / "without" / (k + ".json"))
                for k in ("replay", "transfer", "late")
            ],
        )
        t = r["tests"]["all/merged/both"]
        self.assertEqual(t["rows"]["65"]["terms"][0][0], 68177)
        self.assertLess(t["whole"]["68177"]["prediction"][65], 1.49)
        self.assertEqual(t["whole"]["68177"]["merged"], 57)
        f = r["tests"]["finite/merged/both"]
        self.assertEqual(f["phase"]["144"]["9"]["merged"], 58)
        self.assertGreater(f["rows"]["68"]["terms"][0][1], 1.27)

    def test_incident_point_probability_bound(self):
        r = read("crossing")
        self.assertEqual(r["source"], sha(ROOT / "williams/transfer.json"))
        for k, b in [
            ("point", 0.00332484),
            ("either", 0.00316182),
            ("two", 0.00294492),
        ]:
            v = r["tests"][k]
            self.assertGreater(v["lower"], b)
            self.assertAlmostEqual(v["lower"], v["estimate"], places=9)
        self.assertEqual(r["tests"]["supply"]["estimate"], 0.0)
