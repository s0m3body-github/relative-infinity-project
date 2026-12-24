"""Cross-check measured scores and the adverse transfers against the saved inputs."""

import json
from pathlib import Path
import unittest
import numpy as np
from .data import sha


def path(key):
    return Path("repo/continuity") / f"hydrogen-coherence-{key}.json"


def read(key):
    return json.loads(path(key).read_bytes())


def code(key):
    return sha(Path("rip_queue") / f"coherence_{key}.py")


class Archived(unittest.TestCase):
    def test_hashes(self):
        for key in ("forward", "backward", "dense", "edge", "fraction", "uniform"):
            self.assertEqual(read(key)["code"], code(key))
        for key in ("forward", "backward"):
            self.assertEqual(read(key)["forecast"], sha(path("36-p1-54.4")))
            self.assertEqual(read(key)["forward"], code("forward"))
        for key in ("edge", "dense", "fraction"):
            self.assertEqual(read(key)["score"], sha(path("score-pair")))
        self.assertEqual(read("dense")["edge"], sha(path("edge")))
        self.assertEqual(read("hybrid")["window"], sha(path("window")))
        for key in ("window", "hybrid"):
            self.assertEqual(
                read(key)["code"], sha(Path("rip_queue") / f"transit_{key}.py")
            )
        for k in ("pair", "4", "8", "16"):
            t = read("score-" + k)
            self.assertEqual(t["code"], code("score"))
            self.assertEqual(t["inputs"]["code"], code("scan"))
            self.assertEqual(t["inputs"]["sources"]["coherence_rule.py"], code("rule"))
            self.assertLess(t["replay"]["change"], 1.0e-10)
            self.assertLess(t["defect"], 1.0e-9)
            if k != "pair":
                self.assertEqual(read("uniform")["records"][k], sha(path("score-" + k)))
                self.assertEqual(t["transfer"]["pair"]["file"], sha(path("score-pair")))

    def test_direction(self):
        self.assertEqual(len(read("window")["tests"]), 14)
        self.assertEqual(read("window")["pending"], [])
        for name in ("34-all1", "34-all2"):
            self.assertGreater(
                read("hybrid")["tests"][name]["54.3944"]["readout"]["prediction"][68],
                2.42,
            )
        for key in ("forward", "backward"):
            t = read(key)
            self.assertLess(t["replay"], 2.0e-9)
            for k, v in t["cases"].items():
                a, b = v["prediction"]
                self.assertAlmostEqual(sum(v["terms"]), b - a, places=10)
                if key == "forward":
                    self.assertLess(b, 0.413)
                    self.assertLess(v["numerator_only"], 0.413)
                    self.assertTrue(0.413 < v["denominator_only"] < 0.429)
                    self.assertIn(1 + np.argmax(abs(np.array(v["joint"]))), [4, 6])
                else:
                    self.assertGreater(b, a)
        t = read("36-p1-54.4")
        self.assertEqual(len(t["inputs"]), 113)
        self.assertEqual(
            [x["priority"]["passes"] for x in t["results"].values()],
            [50, 58, 54, 59, 62, 62],
        )
        for name in ("34-base-54.394", "36-base-54.395", "36-base-54.396"):
            a, b = read(name)["record"], t["record"]
            for key in ("code", "detector", "law", "fit", "rates"):
                self.assertEqual(a[key], b[key])
            # Different numerical libraries give small differences in the
            # radial moments. Keep the event identities and fitted rates exact.
            for x, y in zip(a["specs"], b["specs"], strict=True):
                self.assertEqual(x[:4], y[:4])
                self.assertAlmostEqual(x[4], y[4], delta=2.0e-16)
            self.assertEqual(a["mix"].keys(), b["mix"].keys())
            for key in a["mix"]:
                np.testing.assert_allclose(
                    a["mix"][key], b["mix"][key], rtol=0.0, atol=2.0e-16
                )

    def test_score(self):
        t = read("score-pair")["cases"]
        for k in ("shared", "renewed", "fixed+lyman-shared", "fixed+lyman-renewed"):
            self.assertIn("weights", t[k]["ten"])
            self.assertLess(t[k]["all"]["maximum"], -1.0e-8)
        f = t["pooled"]["both"]
        self.assertEqual(f["scores"], dict(nominal=398, ten=526, all=654, both=910))
        self.assertEqual(len(f["weights"]), 44)
        self.assertAlmostEqual(sum(w for _, w in f["weights"]), 1.0)
        self.assertGreater(min(w for _, w in f["weights"]), 0.0)
        e = read("edge")
        d = read("dense")
        np.testing.assert_allclose(
            d["signed"], e["tests"][0]["signed"], atol=2.0e-7, rtol=0.0
        )
        self.assertLess(d["replay"], 2.1e-10)
        self.assertGreater(d["difference_from_scan"], 3.0e-6)
        self.assertLess(d["difference_from_scan"], 4.0e-6)
        self.assertLess(d["defect"], 1.0e-8)
        self.assertTrue(0.99999 < max(abs(np.array(d["signed"]))) < 1.0)
        self.assertEqual(
            [x["scores"]["both"] for x in e["tests"]],
            [910, 905, 898, 890, 832, 858, 781, 808, 689],
        )
        a = read("fraction")
        self.assertFalse(a["unresolved"])
        self.assertEqual(
            [(t["lo"], t["hi"]) for t in a["intervals"]],
            [(0.0, 0.5), (0.5, 0.75), (0.75, 1.0)],
        )
        self.assertTrue(all(t["maximum"] < 0 for t in a["intervals"]))

    def test_controls(self):
        d = read("dense")
        for n, near, wide, far, third in ((34, 61, 48, 34, 6), (36, 59, 51, 43, 7)):
            b = d["results"]["beams"][f"{n}-54.4"]
            self.assertEqual(b["priority"]["passes"], 64)
            self.assertEqual(b["third"]["passes"], third)
            self.assertEqual(
                [
                    d["results"]["widths"][f"{n}-{h}"]["folded"]["priority"]["passes"]
                    for h in (0.01, 0.025, 0.05, 0.1)
                ],
                [64, 64, wide, far],
            )
            self.assertEqual(
                d["fresh"][f"{n}-54.3945"]["result"]["priority"]["passes"], near
            )
        self.assertGreater(d["fresh"]["36-54.3945"]["result"]["prediction"][68], 2.42)
        self.assertEqual(d["fresh"]["36-p1"]["result"]["priority"]["passes"], 48)
        self.assertLess(d["fresh"]["36-p1"]["result"]["prediction"][96], 0.413)
        extrapolate = read("new-36-base-54.396")
        self.assertEqual(extrapolate["dense"], sha(path("dense")))
        self.assertEqual(extrapolate["code"], code("predict"))
        self.assertEqual(extrapolate["result"]["priority"]["passes"], 58)
        self.assertEqual(
            extrapolate["inputs"],
            [read("36-base-54.396")["inputs"][str(i)] for i in range(113)],
        )

    def test_uniform(self):
        for order, size in ((4, 749), (8, 784), (16, 768)):
            t = read("score-" + str(order))
            self.assertLess(t["cases"]["pooled"]["nominal"]["maximum"], 0.0)
            self.assertEqual(
                t["transfer"]["pair"]["tests"]["pooled-both"]["passes"], size
            )
        t = read("uniform")
        self.assertLess(t["checks"]["4-8"]["maximum"], 0.0)
        self.assertIn("weights", t["checks"]["8-16"])
        self.assertGreater(t["transfer"]["8-16"]["positive"], 0)

    def test_mobile(self):
        ref = read("interior")
        self.assertEqual(ref["code"], code("interior"))
        self.assertEqual(ref["dense"], sha(path("dense")))
        self.assertEqual(ref["score"], sha(path("score-pair")))
        self.assertLess(ref["replay"], 2.1e-10)
        for k, r in ref["cases"].items():
            if k == "0.5":
                self.assertLess(r["expanded"]["nominal"]["maximum"], 0)
                self.assertLess(r["original"]["nominal"]["maximum"], 0)
                continue
            self.assertLess(r["expanded"]["all"]["maximum"], 0)
            self.assertIn("weights", r["expanded"]["ten"])
            if k != "1.0":
                self.assertLess(r["original"]["all"]["maximum"], 0)
        t = read("mobile")
        self.assertEqual(t["code"], code("compare"))
        self.assertEqual(t["score"], sha(path("interior")))
        v = t["cases"]["0.9:expanded:ten"]
        self.assertLess(v["replay"], 2.1e-10)
        self.assertEqual(v["fresh"]["36-p1"]["result"]["priority"]["passes"], 64)
        self.assertGreater(v["fresh"]["34-54.3945"]["result"]["prediction"][68], 2.42)
        self.assertLess(v["fresh"]["36-54.3945"]["result"]["prediction"][68], 1.92)

    def test_large(self):
        ref = read("library")
        self.assertEqual(ref["size"], 58860)
        self.assertEqual(
            ref["inputs"]["transit_library.py"],
            sha(Path("rip_queue/transit_library.py")),
        )
        self.assertEqual(
            ref["pairs"], sha(Path("repo/continuity/hydrogen-transit-pairs.json"))
        )
        self.assertEqual(ref["common"]["fraction"], 0.5)
        t = read("compare")
        self.assertEqual(t["code"], code("compare"))
        self.assertEqual(t["score"], sha(path("library")))
        for key, size, pred, near in [
            ("cell-both", 43, 61, 64),
            ("mixed-both", 52, 60, 63),
        ]:
            v = t["cases"][key]
            self.assertEqual(len(v["weights"]), size)
            self.assertEqual(v["weights"], ref["cases"][key]["weights"])
            self.assertLess(v["replay"], 2.1e-10)
            self.assertLess(max(abs(np.array(v["signed"][:910]))), 1.0)
            self.assertEqual(
                v["fresh"]["36-54.3945"]["result"]["priority"]["passes"], near
            )
            more = v["fresh"]["36-p1"]["result"]
            self.assertEqual(more["priority"]["passes"], pred)
            self.assertLess(more["prediction"][96], 0.413)
            self.assertLess(more["prediction"][105], 2.55)
            self.assertLess(abs(more["signed"][68]), 1.0)

    def test_strictly_inside(self):
        a, b = read("pool"), read("combined")
        self.assertEqual(a["code"], code("pool"))
        self.assertEqual(a["source"], sha(path("interior")))
        self.assertEqual(b["score"], sha(path("pool")))
        self.assertEqual(b["code"], code("recheck"))
        for k in ("wide", "interior"):
            self.assertLess(a["cases"][k]["expanded"]["all"]["maximum"], 0.0)
            self.assertIn("weights", a["cases"][k]["original"]["both"])
        self.assertLess(a["cases"]["stable-1-2"]["nominal"]["maximum"], 0.0)
        self.assertLess(a["cases"]["stable-2-3"]["all"]["maximum"], 0.0)
        v = b["cases"]["wide:original"]
        self.assertLess(max(abs(np.array(v["signed"][:910]))), 1.0)
        self.assertEqual(v["fresh"]["36-p1"]["result"]["priority"]["passes"], 49)
        self.assertGreater(v["fresh"]["36-p1"]["result"]["prediction"][68], 2.42)

    def test_first_expansion(self):
        x, y = read("extended"), read("verified")
        self.assertEqual(x["code"], code("extended"))
        self.assertEqual(x["library"], sha(path("library")))
        self.assertEqual(x["compare"], sha(path("compare")))
        self.assertEqual(y["score"], sha(path("extended")))
        self.assertEqual(y["code"], code("recheck"))
        self.assertLess(x["cases"]["coherent"]["nominal"]["maximum"], 0.0)
        for k, size in [("cell", 52), ("mixed", 59)]:
            v = y["cases"][k]
            self.assertEqual(len(v["weights"]), size)
            self.assertEqual(len(v["signed"]), 974)
            self.assertLess(max(abs(np.array(v["signed"]))), 1.0)
            self.assertLess(v["replay"], 2.6e-10)
            self.assertLess(v["defect"], 1.0e-8)
            for n in (34, 36):
                self.assertEqual(
                    v["fresh"][f"{n}-54.3945"]["result"]["priority"]["passes"], 64
                )
                self.assertLess(
                    v["results"]["widths"][f"{n}-0.05"]["folded"]["priority"]["passes"],
                    64,
                )
        for key, counts in [
            ("34-p1-54.4", [55, 51]),
            ("36-p1-54.4", [64, 64]),
            ("34-base-54.395", [62, 64]),
            ("36-base-54.392", [61, 60]),
        ]:
            report = read("follow-" + key)
            self.assertEqual(report["code"], code("follow"))
            self.assertEqual(report["verified"], sha(path("verified")))
            self.assertEqual(len(report["inputs"]), 113)
            self.assertEqual(
                [x["priority"]["passes"] for x in report["results"].values()], counts
            )
        results = read("follow-34-p1-54.4")["results"]
        for k in ("cell", "mixed"):
            for i in (43, 104):
                self.assertGreater(results[k]["signed"][i], 1.0)
        self.assertLess(abs(results["cell"]["signed"][68]), 1.0)
        self.assertLess(results["mixed"]["signed"][68], -2.0)

    def test_second_expansion(self):
        x, y = read("orbitals"), read("final")
        self.assertEqual(x["code"], code("orbitals"))
        self.assertEqual(x["first"], sha(path("extended")))
        self.assertEqual(x["verified"], sha(path("verified")))
        self.assertEqual(x["forecast"], sha(path("follow-34-p1-54.4")))
        self.assertEqual(y["score"], sha(path("orbitals")))
        self.assertEqual(y["code"], code("final"))
        for k, size, near in [("cell", 45, 62), ("mixed", 57, 64)]:
            v = y["cases"][k]
            self.assertEqual(len(v["weights"]), size)
            self.assertEqual(len(v["signed"]), 1038)
            self.assertLess(max(abs(np.array(v["signed"]))), 1.0)
            self.assertLess(v["replay"], 2.1e-10)
            self.assertLess(v["defect"], 1.0e-8)
            for n in (34, 36):
                more = v["fresh"][f"{n}-p1"]["result"]
                self.assertEqual(more["priority"]["passes"], 64)
                self.assertLess(
                    v["fresh"][f"{n}-54.394"]["result"]["priority"]["passes"], 64
                )
                self.assertLess(
                    v["results"]["widths"][f"{n}-0.05"]["folded"]["priority"]["passes"],
                    64,
                )
            self.assertEqual(
                v["fresh"]["34-54.3945"]["result"]["priority"]["passes"], near
            )
        q = read("score-32")
        self.assertEqual(q["code"], code("score"))
        self.assertLess(q["cases"]["pooled"]["nominal"]["maximum"], 0.0)
        self.assertEqual(q["transfer"]["pair"]["tests"]["pooled-both"]["passes"], 769)
        self.assertEqual(read("uniform-32")["records"]["32"], sha(path("score-32")))

    def test_reserved(self):
        for k, counts in [("34-base-54.395", [62, 61]), ("36-base-54.392", [62, 60])]:
            t = read("reserved-" + k)
            self.assertEqual(t["final"], sha(path("final")))
            self.assertEqual(t["code"], code("reserved"))
            self.assertEqual(len(t["inputs"]), 113)
            self.assertEqual(
                [x["priority"]["passes"] for x in t["results"].values()], counts
            )
            for x in t["results"].values():
                self.assertLess(abs(x["signed"][68]), 1.0)
                if k.startswith("36"):
                    self.assertLess(x["signed"][62], -1.0)
                    self.assertLess(x["signed"][67], -1.0)
