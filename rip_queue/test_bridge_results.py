"""Reproduce the crossed orbital diagnostics, including signed adverse transfers."""

from fractions import Fraction
import unittest

import numpy as np
from . import (
    bridge_full as f,
    bridge_expanded as big,
    bridge_source as s,
    bridge_g_compare as g,
)
from .data import sha

c, ROOT = f.c, f.ROOT


def get(tag):
    return c.read(ROOT / (tag + ".json"))


class Crossed(unittest.TestCase):
    def test_complete_backgrounds(self):
        r = get("totals")
        self.assertEqual(len(r["reference"]), 106)
        self.assertEqual(sum(row["priority"] for row in r["reference"]), 64)
        self.assertEqual(r["reference"][96]["lower"], 0.413)
        self.assertEqual(r["reference"][105]["reference"], 2.8526)
        for k in "LH":
            sig = r["inputs"][k]["files"]
            self.assertEqual(len(sig), 113)
            for j in range(113):
                path = c.path(k, j)
                self.assertEqual(sig[path.name], sha(path))
        for k, passes in zip("LABH", [40, 41, 41, 38]):
            u = r["tests"][k]
            self.assertEqual(u["score"]["merged"], passes)
            self.assertLess(abs(u["q"][1] - u["q"][0]), 1.1e-11)
            self.assertAlmostEqual(
                sum(u["partial"]) + u["tail"][-1], u["q"][-1], places=10
            )
        m = r["effects"]["total"]
        self.assertAlmostEqual(m["difference"], 0.06373867, places=7)
        self.assertLess(abs(m["radial_f"]), 0.00166)
        self.assertLess(abs(m["radial_no_f"]), 0.00487)
        self.assertLess(max(m["add_f_low"], m["add_f_high"]), -0.065)

    def test_ladders(self):
        r = get("series")
        self.assertEqual(len(r["inputs"]), 16)
        for name, meta in r["inputs"].items():
            self.assertEqual(meta["sha"], sha(ROOT / "ladder" / name))
        for k, n in [("L", 4), ("B", 6)]:
            v = r["series"][k]
            self.assertEqual(v["changes"], n)
            self.assertEqual(len(v["q"]), 11)
            self.assertLess(v["q"][1], v["q"][7])
            self.assertGreater(get("ladder/" + k + "-1")["orbitals"][-1][-1], 0)
        self.assertLess(get("compare")["checks"]["repeat"]["error"], 3.1e-11)
        t = get("g")
        for path, rec in t["inputs"].items():
            self.assertEqual(rec["sha"], sha(ROOT / "gprobe" / path))
            z = get("gprobe/" + path[:-5])
            self.assertAlmostEqual(
                g.contribution(z), t["tests"][z["key"]][str(z["counts"][-1])]
            )
        for k in "AH":
            self.assertEqual(set(t["tests"][k]), {"0", "1", "4"})

    def test_printed_exponent(self):
        r = get("source")
        self.assertEqual(sha(s.SOURCE), r["source"])
        self.assertEqual(s.lower(), Fraction(r["lower_exact"]))
        self.assertGreater(s.lower(), Fraction(r["upper"]))

    def test_substitutions(self):
        for k, miss in [("A", {65, 66}), ("B", {43, 96, 102, 104})]:
            r = get("switch-" + k)
            self.assertLess(max(r["errors"].values()), 3e-12)
            for name, v in r["tests"].items():
                self.assertEqual(len(v), 64)
                if name == "background":
                    continue
                self.assertEqual(v[0]["merged"], 64)
                self.assertTrue(miss.issubset(v[-1]["missed"]))
                self.assertNotIn(15, v[-1]["missed"])
        b = get("bounds")["tests"]
        self.assertEqual(b["A/merged"]["count"], 1782)
        self.assertGreater(b["A/merged"]["margin"], 0)
        self.assertLess(b["B/absent"]["proof"]["maximum"], 0)
        p = get("profile-36-p2-toggle")["tests"]
        for k, t in p.items():
            proof = t["integer"]
            self.assertEqual(proof["columns"], 182069)
            self.assertLess(Fraction(proof["largest"]), 0)
            self.assertEqual(proof["ceiling"] < 0.413, k == "1718/original")

    def test_complete_transfers(self):
        prior = f.cs.ROOT / "confirm.json"
        for k in "LH":
            t = get("full-" + k)
            self.assertEqual(t["source"], sha(prior))
            self.assertEqual(set(t["tests"]), set(c.read(prior)["tests"]))
            self.assertEqual(len(t["tests"]), 5)
            self.assertEqual(len(t["paired"]), 16)
            for j in range(1, 17):
                v = t["paired"][str(j)]
                self.assertEqual(sha(f.wavefile(k, j)), v["file"])
                self.assertLess(max(v["error"], v["defect"]), 1.0e-7)
            self.assertLess(max(t["checks"].values()), 1.0e-8)
            for r in t["tests"].values():
                self.assertEqual(len(r["prediction"]), 106)
                self.assertNotIn(15, r["missed"])
                self.assertAlmostEqual(r["orders"][-1], r["prediction"][105], places=10)
                if k == "L":
                    self.assertGreater(r["signed"][43], 1)
                    self.assertLess(r["signed"][66], -1)
                    self.assertEqual(r["absolute"]["support"], "williams")

    def test_difference_certificates(self):
        for k in "LH":
            v = get("effect-" + k)["tests"]
            self.assertEqual(len(v), 4)
            for key, r in v.items():
                lo = r["integer"]
                self.assertEqual(lo["columns"], 182069)
                self.assertLess(Fraction(lo["largest"]), 0)
                self.assertEqual(key, lo["observable"][0] + "/" + lo["subtract"])
                self.assertFalse(any("/105:" in label for label, w in r["dual"]))
                self.assertAlmostEqual(lo["floor"], r["estimate"], places=7)

    def test_forward_intensity_margin(self):
        switch = get("switch-B")["tests"]
        cutoff = Fraction("0.413")
        for key, t in get("full-H")["tests"].items():
            old = switch[key][-1]
            p, q = map(Fraction, old["counts"][96])
            u, v = map(Fraction, t["counts"][96])
            self.assertAlmostEqual(float(q), old["prediction"][105], places=12)
            self.assertAlmostEqual(float(v), t["prediction"][105], places=12)
            self.assertLess(u / q, cutoff)
            self.assertLess(p / v, cutoff)
            self.assertEqual(u / v > cutoff, key.startswith("pulse/"))
            total = (u - cutoff * v) - (p - cutoff * q)
            self.assertEqual(total, (u - p) + cutoff * (q - v))
            if key.startswith("pulse/"):
                fraction = cutoff * (q - v) / total
                self.assertGreater(fraction, Fraction("0.74"))
                self.assertLess(fraction, Fraction("0.76"))

    def test_pulse_at_fixed_weights(self):
        for k, r in get("full-H")["tests"].items():
            self.assertEqual(r["absolute"]["support"], "gap")
            if k.startswith("pulse/"):
                self.assertEqual(r["merged"], 64)
                self.assertLess(r["prediction"][96], 0.41309)
            else:
                self.assertIn(96, r["missed"])
        t = get("widths")["tests"]
        self.assertEqual(len(t), 12)
        for tag, r in t.items():
            name, x = tag.split("/")
            self.assertEqual(r["original"] == 1718, name == x)
            self.assertLess(r["L"]["merged"], 64)
            if x == "0.0":
                self.assertEqual(r["H"]["merged"], 57 if name == "0.25" else 64)
        self.assertIn(15, t["0.25/0.05"]["H"]["missed"])

    def test_common_fit_in_dense_detector(self):
        joint = get("joint-LH")["tests"]["1718/merged"]
        self.assertEqual(joint["count"], 1846)
        self.assertGreater(joint["margin"], 0)
        self.assertAlmostEqual(joint["level"], 1.25)
        self.assertAlmostEqual(sum(w for _, w in joint["trial"]), 1.0)
        self.assertTrue(all(w > 0 for _, w in joint["trial"]))
        self.assertTrue(all(r["merged"] == 64 for r in joint["scores"].values()))
        data = {}
        big.inputs(data)
        cat = f.cs.fr.catalog()
        for k in "LH":
            name = "target-" + k
            d = f.detector(k, {})
            table = data[name][0]
            self.assertEqual(table.shape, (182069, 106, 2))
            y = np.zeros((106, 2))
            for i, w in joint["trial"]:
                v = d.counts(*f.cs.fr.scatter(d.packets, cat[i]))
                np.testing.assert_allclose(v, table[i], rtol=0.0, atol=1.0e-9)
                y += w * v
            np.testing.assert_allclose(
                y, joint["scores"][name]["counts"], rtol=0.0, atol=1.0e-9
            )
            self.assertEqual(f.cs.st.h.read(y)["merged"], 64)

    def test_absolute_support_for_all_mixtures(self):
        prior = c.read(f.cs.ROOT / "integer.json")["tests"]
        lower = prior["calibration/1718/original/-1"]["floor"]
        upper = prior["calibration/1718/original/1"]["ceiling"]
        for k in "LH":
            tests = get("effect-" + k)["tests"]
            lo = lower + tests[f"target-{k}/34-p2"]["integer"]["floor"]
            hi = upper - tests[f"34-p2/target-{k}"]["integer"]["floor"]
            if k == "L":
                self.assertGreater(lo, 2.55)
                self.assertLess(hi, 3.03)
            else:
                self.assertGreater(lo, 2.343)
                self.assertLess(hi, 2.55)

    def test_sensitivity(self):
        tests = get("robust")["tests"]
        self.assertEqual(len(tests), 6)
        for tag, r in tests.items():
            n = int(tag.split("/")[0])
            self.assertGreater(r["integer"]["floor"], 0.055)
            self.assertLess(Fraction(r["integer"]["largest"]), 0)
            for k, w in r["dual"]:
                self.assertNotIn("/105:", k)
                if n == 1718:
                    self.assertFalse(big.cal.absolute(k))
