"""Regression controls on the archived angular extension and the measurement decision."""

from fractions import Fraction
import unittest
from . import g_records as rec, g_forecast as p, g_seventh as seventh, g_table as tab
from .data import sha

ROOT = rec.ROOT


def load(file):
    return rec.read(ROOT / (file + ".json"))


class Archive(unittest.TestCase):
    def test_completed_inputs(self):
        files = set()
        for k in "AH":
            f = load("full-" + k)
            self.assertEqual(f["code"], [sha(m.__file__) for m in (rec, p.third, p)])
            self.assertEqual(len(f["inputs"]["files"]), 113)
            self.assertEqual(f["inputs"]["counts"][-1], 4)
            self.assertEqual(f["exits"]["6"]["g_positive"], 15)
            self.assertEqual(f["exits"]["6"]["g_open"], 15)
            self.assertLess(f["inputs"]["defect"], 1.0e-7)
            self.assertLess(max(f["checks"].values()), 1.0e-7)
            for j in range(113):
                path = rec.path(k, j, 4)
                self.assertEqual([str(path), sha(path)], f["inputs"]["files"][str(j)])
                files.add(path)
                rec.sector(k, j, 4)
            self.assertEqual(rec.check_six(k, True), f["inputs"]["independent"])
            files.add(rec.control(k))
        self.assertEqual(len(files), 228)
        for j in (11, 12):
            copy = load("cross")[str(j)]
            self.assertLess(max(copy["errors"].values()), 1.0e-7)
            self.assertEqual(
                copy["hash"],
                [sha(ROOT / sub / f"H4-{j}.npz") for sub in ("low", "cross")],
            )

    def test_frozen(self):
        for k in "AH":
            for scope in ("base", "middle", "full"):
                title = f"{scope}-{k}"
                doc = load(title)
                more = load("seventh-" + title)
                self.assertEqual(more["source"], sha(ROOT / (title + ".json")))
                self.assertEqual(len(doc["tests"]), 6)
                tests = doc["tests"] | more["tests"]
                self.assertEqual(len(tests), 7)
                for name, t in tests.items():
                    self.assertEqual(len(t["signed"]), 106)
                    self.assertEqual(len(t["third"]["original"]["signed"]), 20)
                    self.assertEqual(t["absolute"]["support"], "gap")
                    self.assertEqual(t["original"] + 1, t["merged"])
                    self.assertNotIn(15, t["missed"])
                    if scope == "middle":
                        self.assertIn(96, t["missed"])
                    if scope == "full":
                        self.assertTrue({0, 46, 65}.issubset(t["missed"]))
                        self.assertLess(t["signed"][0], -1)
                        self.assertGreater(t["signed"][46], 1)
                        self.assertGreater(t["signed"][65], 1)
                        self.assertTrue(
                            {15, 43, 66, 96, 102, 104}.isdisjoint(t["missed"])
                        )
                        if k == "H":
                            self.assertIn(61, t["missed"])
                    self.assertEqual(
                        t["third"]["adjusted"]["missed"],
                        [17] if k == "H" and name != seventh.NAME else [],
                    )
                if scope != "middle":
                    self.assertEqual(doc["third_background"]["original"]["passes"], 20)
                if scope == "base":
                    self.assertEqual(tests[seventh.NAME]["merged"], 64)

    def test_libraries(self):
        data = {}
        tab.inputs(data, ("A", "H", "A4", "H4"))
        for k, (y, h) in data.items():
            meta = load(k)
            self.assertEqual(
                meta["source"],
                sha(
                    ROOT
                    / (("full" if k.endswith("4") else "base") + "-" + k[5] + ".json")
                ),
            )
            self.assertGreaterEqual(meta["checked"], 73)
            self.assertLess(meta["balance"], 1.0e-8)
            self.assertLess(max(meta["error"]), 1.0e-9)
            self.assertEqual(y.shape, (182069, 106, 2))
            self.assertEqual(h.shape, (182069, 20))

    def test_old_bound(self):
        b = load("integer-base")["tests"]
        self.assertEqual(b["1718/merged/all"]["count"], 1886)
        self.assertGreater(Fraction(b["1718/merged/all"]["least"]), 0)
        self.assertGreater(b["bound"]["lower"], 1.22366934)
        self.assertEqual(len(b["bound"]["upper_third"]), 4)
        self.assertFalse(b["bound"]["lower_third"])
        t = load("core")["tests"]
        self.assertEqual(len(t), 15)
        self.assertAlmostEqual(t["D/P30"]["lower"], 1.2183975, 6)
        self.assertAlmostEqual(t["S/D/P20/P30"]["lower"], b["bound"]["lower"], 7)
        for key, v in {"1656": 0.162645, "1696": 0.358011, "1862": 0.374781}.items():
            self.assertAlmostEqual(load("share")["tests"][key]["lower"], v, 5)

    def test_scale_exclusion(self):
        report = load("scale-full")
        for mode, extra, count in [
            ("merged", "all", 2054),
            ("absent", "all", 2028),
            ("absent", "none", 1948),
        ]:
            t = report["tests"][f"1718/{mode}/{extra}"]
            self.assertLess(t["proof"]["maximum"], 0.0)
            self.assertEqual(t["proof"]["columns"], 182069)
            self.assertEqual(t["count"], count)
            if mode == "absent":
                self.assertFalse(any("/105:" in k for k, w in t["dual"]))
        self.assertIn("trial", report["tests"]["1718/relative/all"])
        for prep in ("ideal", "stage-survival"):
            for ext in (".json", ".md"):
                file = prep + ext
                self.assertEqual(sha(ROOT / file), sha(rec.f.ROOT / file))

    def test_integer_differences(self):
        tests = load("effect")["tests"]
        for k in ("atom-A", "atom-H"):
            new = k + "4"
            self.assertLess(tests[new + "/" + k]["integer"]["floor"], 0.0)
            self.assertGreater(tests[k + "/" + new]["integer"]["floor"], 0.0079)
            lo = tests[new + "/-1"]["integer"]
            hi = tests[new + "/1"]["integer"]
            self.assertGreater(lo["floor"], 2.343)
            self.assertLess(hi["ceiling"], 2.55)
            self.assertLess(Fraction(hi["largest"]), 0)
            self.assertLess(Fraction(lo["largest"]), 0)
        check = load("angles")["three"]
        self.assertGreater(Fraction(check["exact"]["least"]), 0)
        self.assertEqual(check["scores"]["atom-A4"]["merged"], 64)
        self.assertEqual(check["scores"]["atom-H4"]["missed"], [61])
        self.assertEqual(check["scores"]["target-L"]["missed"], [43, 66, 68, 104])

    def test_paper(self):
        t = load("partial")
        for atom in ("base-A", "base-H", "full-A", "full-H"):
            self.assertLess(t[atom + "/background"]["middle"], 16.0)
            self.assertGreater(t[atom + "/" + seventh.NAME]["middle"], 39.0)
        for k in ("PECS", "CCC"):
            self.assertLess(t[k]["middle"], 15.0)
            self.assertGreater(t[k]["first"], 81.0)

    def test_best_count(self):
        omitted = load("isolate")
        t = omitted["tests"]["H4-40"]
        self.assertEqual(list(t["other"]), ["atom-H4/61:upper"])
        self.assertEqual(t["count"], 2053)
        self.assertGreater(Fraction(t["exact"]["least"]), 0)
        self.assertGreater(omitted["ratio"]["lower"], 0.46860729)
        self.assertTrue(all("/105:" not in k for k, w in omitted["ratio"]["dual"]))
        self.assertLess(Fraction(load("ratio")["proof"]["maximum"]), 0)
        self.assertLess(Fraction(load("integer-full")["tests"]["bound"]["maximum"]), 0)
        for k, r in load("relax")["tests"].items():
            self.assertTrue(r["out_of_range"])
            self.assertGreater(r["lower"]["lower"], 1.25)
            self.assertLess(r["lower"]["lower"], r["level"])
            self.assertLess(r["level"] - r["lower"]["lower"], 0.00002)
            self.assertGreater(Fraction(r["strict"]["least"]), 0)
        tests = load("scale-full")["tests"]
        self.assertEqual(len(tests), 21)
        for n in (694, 950):
            self.assertIn("trial", tests[f"{n}/merged/all"])
            self.assertIn("trial", tests[f"{n}/absent/all"])
