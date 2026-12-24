"""Preserve the selected gains and adverse detectors from the open-channel study."""

import json
from pathlib import Path
import unittest
import numpy as np
from . import resolved_middle as rm
from .data import sha


def receipt(name):
    return Path("repo/continuity") / f"hydrogen-resolved-{name}.json"


def read(name):
    return json.loads(receipt(name).read_bytes())


class Archived(unittest.TestCase):
    def test_links(self):
        for name, parents in dict(
            joint=["panel"],
            audit=["panel", "joint"],
            spin=["joint"],
            phase=["joint"],
            verify=["audit", "spin"],
            middle=["spin"],
        ).items():
            record = read(name)
            for k in parents:
                self.assertEqual(record[k], sha(receipt(k)))
        self.assertEqual(read("panel")["digest"], read("spin")["digest"])

    def test_library(self):
        data = read("panel")
        self.assertLess(data["defect"], 1e-10)
        for tag in ("resolved", "common"):
            a = data["search"][tag]
            self.assertEqual(a["count"], 30720)
            self.assertFalse(a["joint"])
            self.assertLess(a["best"], 47)
        self.assertEqual(data["search"]["resolved"]["forward"], [22404])
        self.assertEqual(data["search"]["common"]["forward"], [])
        self.assertLess(data["mixtures"]["common-forward"]["maximum"], -1e-6)
        for n in (34, 36):
            self.assertGreater(data["bounds"][f"resolved-inner-{n}"]["attained"], 0.413)
            self.assertLess(data["bounds"][f"common-inner-{n}"]["upper"], 0.413)
        for label in (
            "resolved-54",
            "combined-54",
            "resolved-width-2",
            "combined-width-2",
        ):
            self.assertLess(read("joint")["cases"][label]["maximum"], -1e-6)

    def test_counterfactual(self):
        a = read("audit")["results"]
        for n in (34, 36):
            c = f"{n}-54.4"
            self.assertEqual(
                a["resolved-control"]["beams"][c]["priority"]["passes"], 64
            )
            for k in ("common", "isolated"):
                self.assertLess(
                    a["resolved-control-" + k]["beams"][c]["prediction"][96], 0.413
                )
        t = read("phase")["cases"]["resolved-control-34-0.05"]
        self.assertEqual(t["passes"][1], [39, 52, 42, 40, 61])

    def test_joint(self):
        result = read("verify")
        self.assertLess(max(result["errors"].values()), 2e-9)
        spin = read("spin")
        self.assertLess(spin["cases"]["resolved-both"]["maximum"], -1e-6)
        self.assertAlmostEqual(spin["baseline"], 6.62426095e-8, places=13)
        for tag, size, rows in [
            ("all-both", 29, 282),
            ("resolved-angles-both", 22, 272),
        ]:
            v = result["results"][tag]
            t = spin["cases"][tag]
            self.assertEqual(len(t["weights"]), size)
            self.assertEqual(len(t["signed"]), rows)
            self.assertLess(max(map(abs, t["signed"])), 1.0)
            for n in (34, 36):

                def get(e):
                    return v["beams"][f"{n}-{e}"]

                self.assertEqual(get(100)["training_passes"], 25)
                self.assertEqual(get(100)["priority"]["passes"], 23)
                self.assertEqual(get(50)["priority"]["passes"], 28)
                self.assertGreater(get(54.4)["james_signed"], 1.0)
                for k in ("combined", "rev"):
                    self.assertLessEqual(abs(v["bracket"][k]), 2.0)
                    for e in (57, 77, 107, 147, 197):
                        self.assertLessEqual(abs(get(e)[k]), 2.0)
                if tag == "all-both":
                    self.assertEqual(get(54.4)["priority"]["passes"], 64)
                    self.assertLess(get(54)["priority"]["passes"], 11)
                    self.assertLess(
                        v["widths"][f"{n}-0.01"]["folded"]["signed"][68], -1.0
                    )
                else:
                    self.assertEqual(get(54)["priority"]["passes"], 11)
                    for width in ("0.01", "0.025", "0.05"):
                        folded = v["widths"][f"{n}-{width}"]["folded"]
                        self.assertTrue(
                            np.all(abs(np.array(folded["signed"])[rm.PRESERVE]) <= 1)
                        )
                        self.assertGreater(folded["signed"][99], 1.0)
                        self.assertLess(folded["signed"][63], -1.0)

    def test_middle(self):
        result = read("middle")
        for family in ("resolved", "all"):
            cases = result["cases"]
            self.assertLess(cases[family + "-pair"]["maximum"], -1e-6)
            self.assertLess(cases[family + "-light-only"]["maximum"], -1e-6)
            self.assertLess(max(map(abs, cases[family + "-medium"]["signed"])), 1.0)
            lo, hi = result[family + "-bracket"]
            self.assertTrue(2.8 < lo < hi < 3.0)
