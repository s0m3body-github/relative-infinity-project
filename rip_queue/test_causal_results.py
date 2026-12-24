"""Guard the pulse assumptions, sector receipts, transfer scores and exclusions."""

import unittest
from fractions import Fraction
from . import causal_probe as probe
from .data import sha

ROOT = probe.ROOT


def doc(name):
    return probe.p.snap.read(ROOT / (name + ".json"))


class Results(unittest.TestCase):
    def test_completed_offsets(self):
        t = doc("offsets")
        self.assertEqual(len(t["reports"]), 32)
        self.assertEqual(t["checked"], 156)
        self.assertLess(t["maximum"], 2.0e-10)
        self.assertEqual(
            sum(v["merged"] for v in t["tests"]["omit-combined"].values()), 1972
        )
        self.assertEqual(len(doc("offset-library/manifest")["files"]), 12)

    def test_frozen_trials(self):
        t = doc("transfer")
        self.assertLess(t["checks"]["balance"], 1.0e-10)
        self.assertLess(t["checks"]["counts"], 1.0e-9)
        self.assertLess(t["checks"]["remaining"], 1.0e-13)
        r = t["tests"]["direct"]
        self.assertEqual(
            [r[str(k)]["total"] for k in probe.p.WIDTHS], [950, 936, 924, 894]
        )
        a = r["0.02"]["scores"]
        self.assertGreater(a["36"]["signed"][15], 1.0)
        self.assertLess(a["34-p2"]["signed"][96], -1.0)
        self.assertEqual(a["spin-alt"]["missed"], [])
        for name in ("finite", "omit-finite"):
            self.assertTrue(all(c["total"] == 950 for c in t["tests"][name].values()))

    def test_scope_and_offset_transfer(self):
        small = doc("search")["tests"]
        for w in probe.p.WIDTHS:
            self.assertLess(small[f"nearby/{w}/absent"]["proof"]["maximum"], 0.0)
        x = doc("confirm")
        self.assertEqual(x["source"], sha(ROOT / "bounds.json"))
        self.assertEqual(len(x["tests"]), 5)
        self.assertEqual(len(x["transfer"]), 20)
        keys = set(doc("bounds")["names"])
        self.assertEqual(len(keys), 12)
        self.assertFalse(keys.intersection(x["transfer"]))
        for t in x["tests"].values():
            self.assertEqual(t["total"], 950)
            self.assertTrue(all(t["scores"][k]["merged"] == 64 for k in keys))
            self.assertLess(t["transfer"]["total"], 1280)
            self.assertEqual(t["wide"]["full"], 0)
        self.assertEqual(x["tests"]["full/0.0/merged/1718"]["transfer"]["total"], 1257)

    def test_two_angles(self):
        a = doc("angles")
        A, B = a["sufficient"]
        self.assertEqual((A, B), ("34-p2-54.3943/96:lower", "36-p2-54.3943/65:lower"))
        for k in [A, B, "baseline"]:
            self.assertGreater(a["tests"][k]["estimate"], 2.55)
        self.assertLess(a["tests"][A + "," + B]["bound"], 2.54850)
        self.assertFalse(
            any("/105:" in k for t in a["tests"].values() for k, w in t["dual"])
        )
        tol = doc("tolerance")["tests"]
        self.assertLess(tol[A]["bound"], 0.413)
        self.assertGreater(tol[A]["estimate"], 0.4125)
        self.assertLess(tol[B]["bound"], 1.445)
        for t in doc("integer")["tests"].values():
            self.assertEqual(t["columns"], 182069)
            self.assertLess(Fraction(t["largest"]), 0)
        self.assertEqual(
            sum(
                k.startswith(("angles/", "integral/", "tolerance/"))
                for k in doc("integer")["tests"]
            ),
            8,
        )

    def test_fresh_sectors(self):
        p = doc("probe")
        self.assertEqual(len(p["sectors"]), 6)
        for f, r in p["sectors"].items():
            self.assertEqual(sha(ROOT / "sectors" / f), r["sha"])
        for t in p["tests"].values():
            self.assertGreater(t["local"]["delay_fs"], t["center"]["delay_fs"])
            self.assertLess(
                abs(t["frozen"]["delay_fs"] / t["local"]["delay_fs"] - 1.0), 0.0024
            )
            for x in [
                t["local"],
                t["center"],
                t["frozen"],
                *t["radius"].values(),
                *t["offset"].values(),
            ]:
                self.assertAlmostEqual(x["delay_fs"], x["derivative_fs"], places=7)
