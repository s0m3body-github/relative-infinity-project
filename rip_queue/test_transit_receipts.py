"""Preserve training, signed adverse readings and the independent dense replays."""

import json
from pathlib import Path
import unittest
import numpy as np
from .data import sha
from . import transit_predict as p


def path(name):
    return Path("repo/continuity") / f"hydrogen-transit-{name}.json"


def read(name):
    return json.loads(path(name).read_bytes())


class Archived(unittest.TestCase):
    def test_dependencies(self):
        for (
            name
        ) in "panel score window hybrid robust pool compare audit low joint union pairs duo switch more-window more-hybrid".split():
            code = {"duo": "union"}.get(name, name.removeprefix("more-"))
            self.assertEqual(
                read(name)["pool" if name == "pool" else "code"],
                sha(Path("rip_queue") / f"transit_{code}.py"),
            )
        for k, v in {
            "score": ["panel"],
            "hybrid": ["window"],
            "robust": ["score", "hybrid"],
            "pool": ["robust"],
            "compare": ["score", "robust"],
            "audit": ["score"],
            "low": ["audit", "score"],
            "joint": ["low"],
            "pairs": ["joint"],
            "union": ["joint"],
            "duo": ["joint", "pairs"],
            "switch": ["pairs"],
        }.items():
            for parent in v:
                self.assertEqual(read(k)[parent], sha(path(parent)))
        self.assertEqual(read("more-hybrid")["window"], sha(path("more-window")))
        self.assertEqual(read("compare")["wide"], sha(path("pool")))
        self.assertEqual(read("audit")["record"]["code"], sha(p.__file__))

    def test_instability(self):
        t = read("more-window")["tests"]
        self.assertGreaterEqual(len(t), 11)
        self.assertGreater(t["36-base"]["drift"]["coherent"], 0.106)
        self.assertLess(t["36-p1"]["drift"]["coherent"], 1.1e-5)
        self.assertLess(t["36-p2"]["drift"]["coherent"], 2.7e-6)
        for label, v in t.items():
            for wave in v["data"]:
                self.assertLess(wave["defect"], 1e-8)
                self.assertLess(wave["replay"], 2e-8)
        h = read("more-hybrid")["tests"]
        self.assertEqual(t.keys(), h.keys())
        for e in ("54.3943", "54.3944"):
            for k in ("p1", "p2"):
                self.assertLess(h["36-" + k][e]["readout"]["prediction"][68], 1.68)
                self.assertGreater(h["34-" + k][e]["readout"]["prediction"][68], 2.42)

    def test_screen(self):
        panel = read("panel")
        self.assertLess(panel["replay"], 2e-8)
        self.assertEqual(len(panel["cases"]), 14)
        self.assertTrue(all(v["refit"]["maximum"] < 0 for v in panel["cases"].values()))
        s = read("score")
        self.assertEqual(s["size"], 510)
        self.assertEqual(
            set(k for k, t in s["cases"].items() if "both" in t), set(p.KEYS)
        )
        r = read("robust")
        self.assertLess(r["replay"], 2e-8)
        a = read("audit")
        self.assertLess(a["errors"]["signed"], 2e-7)
        for k in p.KEYS:
            self.assertEqual(len(s["cases"][k]["both"]["full_signed"]), 826)
            m = a["results"][k]["report"]
            self.assertEqual(m["controls"], 154)
            self.assertEqual(sum(abs(v) <= 1 for v in m["spin_signed"]), 32)
            self.assertEqual(m["priority"][:3], [[64, 64]] * 3)
            self.assertLess(sum(m["priority"][3]), 128)
        self.assertEqual(
            [sum(r["cases"][k]["passes"]) for k in p.KEYS],
            [482, 491, 512, 512, 512, 508],
        )
        self.assertLess(r["cases"]["coherent"]["refit"]["maximum"], 0)

    def test_pool_and_holdout(self):
        v = read("pool")
        self.assertEqual(v["size"], 58860)
        self.assertEqual(len(v["cases"]["both"]["full_signed"]), 1338)
        self.assertEqual(len(v["cases"]["both"]["weights"]), 45)
        c = read("compare")
        self.assertLess(c["replay"], 2e-7)
        for n in (34, 36):
            a = c["points"][f"{n}-54.3945"]
            self.assertEqual(len(a["inputs"]), 113)
            for k in ("cell", "half-cell", "cell-gauss"):
                self.assertEqual(a["results"][k]["priority"]["passes"], 64)
            self.assertEqual(a["wide"]["results"]["p1"]["priority"]["passes"], 64)
        self.assertEqual(a["wide"]["results"]["both"]["missed"], [62])
        self.assertGreater(a["results"]["coherent"]["prediction"][68], 2.87)

    def test_low(self):
        low = read("low")
        joint = read("joint")
        self.assertLess(low["replay"], 2e-7)
        for k in p.KEYS:
            self.assertIn("weights", low["cases"][k]["16.5-only"])
            self.assertLess(joint["cases"][k]["16.5"]["nominal"]["maximum"], 0)
        self.assertLess(joint["cases"]["pooled"]["both"]["ten"]["maximum"], 0)
        pairs = read("pairs")["cases"]
        self.assertEqual(len(pairs), 15)
        self.assertEqual(
            [k for k, t in pairs.items() if "weights" in t], ["coherent+cell"]
        )
        switches = read("switch")
        self.assertEqual(len(switches["cases"]), 52)
        self.assertTrue(all(t["maximum"] < 0 for t in switches["cases"].values()))
        self.assertEqual(
            [(t["lo"], t["hi"]) for t in switches["intervals"] if t["maximum"] < 0],
            [(0.0, 0.5), (0.5, 1.0)],
        )

    def test_dense_nominal(self):
        for name in ("union", "duo"):
            a = read(name)
            self.assertEqual(len(a["signed"]), 398)
            self.assertLessEqual(max(abs(np.array(a["signed"]))), 1.0)
            self.assertLess(a["replay"], 2e-7)
            for n in (34, 36):
                for e, count in [("16.5", 30), ("30", 12), ("54.4", 64)]:
                    result = a["results"]["beams"][f"{n}-{e}"]
                    self.assertEqual(result["priority"]["passes"], count)
                self.assertLess(result["third"]["passes"], 10)
                self.assertLess(
                    a["results"]["widths"][f"{n}-0.01"]["folded"]["priority"]["passes"],
                    64,
                )
                self.assertLess(
                    a["fresh"][f"{n}-54.3945"]["results"]["combined"]["prediction"][68],
                    1.92,
                )

    def test_large_coherent_exclusion(self):
        from . import transit_expand as expand

        a = read("expand")
        self.assertEqual(a["expand"], sha(expand.__file__))
        self.assertEqual(a["low"], sha(path("low")))
        self.assertEqual(a["size"], 58860)
        v = a["cases"]["nominal"]
        self.assertEqual(v["conditions"], 398)
        self.assertLess(v["maximum"], -8e-4)
        self.assertEqual(len(v["edges"]), 50)
        self.assertEqual(set(edge[0] for edge in v["edges"]), {0.0, 16.5, 30, 54, 100})

    def test_next(self):
        a = read("next")
        self.assertEqual((a["n"], a["energy"]), (36, 54.394))
        self.assertEqual(a["record"]["fit"], sha(path("score")))
        self.assertEqual(len(a["inputs"]), 113)
        self.assertEqual(
            [a["results"][k]["priority"]["passes"] for k in p.KEYS],
            [59, 60, 62, 64, 64, 62],
        )
        self.assertEqual(a["results"]["cell"]["missed"], [62, 68])
        self.assertLess(a["results"]["cell"]["prediction"][68], 1.92)
        self.assertEqual(read("more-window")["pending"], ["34-all1", "34-all2"])
