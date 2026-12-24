"""Preserve the accepted and adverse hydrogen patterns, beam tests and spin readings."""

import hashlib
import json
from pathlib import Path
import unittest
import numpy as np
from . import flight_scores as fs
from .data import sha


def receipt(name):
    return Path("repo/continuity") / f"hydrogen-flight-{name}.json"


def read(name):
    return json.loads(receipt(name).read_bytes())


class Archived(unittest.TestCase):
    def test_links(self):
        for name, parents in dict(
            origin=["panel"],
            smooth=["origin"],
            stability=["smooth", "origin", "panel"],
            audit=["origin", "panel", "stability", "conflict"],
            conflict=["stability"],
        ).items():
            data = read(name)
            for k in parents:
                self.assertEqual(data[k], sha(receipt(k)))
            self.assertEqual(
                data["code"], sha(Path(__file__).with_name(f"flight_{name}.py"))
            )
        hosts = read("hosts")
        p = read("panel")
        self.assertEqual(p["sources"], {k: sha(path) for k, path in fs.SOURCES.items()})
        self.assertEqual(p["code"], sha(fs.__file__))
        self.assertEqual(p["trials"], sha(Path(__file__).with_name("flight_trials.py")))
        self.assertEqual(p["inputs"]["flight_memory.py"], sha(fs.fm.__file__))
        self.assertEqual(
            hosts["hosts"], {"brain": 320, "brain-d1": 140, "brain-d2": 140}
        )
        h = hashlib.sha256()
        for i in range(320):
            h.update(hosts["files"][f"{i:03d}.npz"]["sha"].encode())
        self.assertEqual(h.hexdigest(), p["digest"])
        for row in hosts["exact_samples"].values():
            self.assertLess(max(row.values()), 2e-10)

    def test_frozen(self):
        p = read("panel")
        self.assertEqual(p["size"], 30636)
        self.assertLess(p["defect"], 1e-10)
        for t in p["singles"].values():
            self.assertEqual(t["joint"], [0] * 5)
            self.assertEqual(t["controlled"], 0)
        self.assertEqual(p["singles"]["length-256-resolved"]["forward"][0], 13)
        self.assertEqual(p["singles"]["coherent-resolved"]["forward"][0], 1)
        for key, d in p["frozen"].items():
            self.assertEqual(len(d), 8)
            for t in d.values():
                self.assertFalse(
                    t["priority"][0] == [64, 64]
                    and t["controls"] == 154
                    and t["spin_passes"] == 22
                )
        self.assertEqual(
            p["frozen"]["resolved-angles-both"]["coherent"]["priority"][0], [52, 50]
        )
        self.assertEqual(
            p["frozen"]["resolved-angles-both"]["time-8192"]["priority"][0], [41, 44]
        )
        for k in (
            "training-full",
            "times-full",
            "finite-full",
            "plus-50",
            "all-50",
            "all-100",
        ):
            self.assertLess(p["cases"][k]["maximum"], -1e-8)

    def test_fits(self):
        a = read("origin")["cases"]
        b = read("stability")["cases"]
        for k in (
            "release",
            "time-8192",
            "time-2048",
            "time-512",
            "time-128",
            "length-4096",
            "length-1024",
            "width",
        ):
            self.assertLess(a[k]["maximum"], -1e-8)
        for t, count, first in [
            (a["length-256"], 304, [56, 56]),
            (b["spread-width"], 432, [55, 55]),
            (b["hybrid-small"], 442, [56, 55]),
        ]:
            self.assertEqual(len(t["labels"]), count)
            self.assertLess(max(map(abs, t["signed"])), 1.0)
            self.assertAlmostEqual(sum(w for k, w in t["weights"]), 1.0)
            self.assertGreater(min(w for k, w in t["weights"]), 0.0)
            d = t["details"]
            self.assertEqual(d["controls"], 154)
            self.assertEqual(d["spin_passes"], 22)
            self.assertEqual(d["priority"][0], [64, 64])
            self.assertEqual(d["priority"][1 if count == 304 else 2], first)
            if count > 304:
                self.assertEqual(d["priority"][1], [64, 64])
                self.assertTrue(np.all(np.asarray(d["signed"])[2, :, [63, 68]] < -1))
        self.assertEqual(sum(b["spread-width"]["fractions"][1:5]), 0.0)
        self.assertLess(max(map(abs, b["hybrid-small"]["details"]["spin_signed"])), 1.0)
        self.assertEqual(b["hybrid-medium"]["details"]["priority"][:3], [[64, 64]] * 3)
        self.assertLess(b["hybrid-medium-all"]["maximum"], -1e-8)
        self.assertLess(read("conflict")["reduced"]["maximum"], -1e-8)

    def test_direct_and_smooth(self):
        a = read("audit")
        self.assertLess(max(a["errors"].values()), 2e-9)
        for k in ("length-256", "hybrid-small", "spread-width"):
            b = a["results"][k]["beams"]
            for n in (34, 36):
                t = b[f"{n}-54.4"]
                self.assertEqual(t["priority"]["passes"], 64)
                self.assertLess(t["third"]["passes"], 10)
                self.assertLess(b[f"{n}-16.5"]["priority"]["passes"], 30)
                self.assertEqual(b[f"{n}-50"]["priority"]["passes"], 28)
                self.assertEqual(b[f"{n}-54"]["priority"]["passes"], 11)
                self.assertEqual(b[f"{n}-100"]["training_passes"], 25)
            self.assertLess(b["12-54.4"]["priority"]["passes"], 40)
        self.assertGreater(a["results"]["spread-width"]["beams"]["12-107"]["rev"], 2.0)
        self.assertLess(a["results"]["hybrid-small"]["beams"]["12-107"]["rev"], 2.0)
        s = read("smooth")
        self.assertLess(max(s["stats"].values()), 2e-9)
        for key, vals in [("length-256", [62, 55]), ("hybrid-width", [60, 58])]:
            d = s["results"][key]
            self.assertEqual(d["triplet"]["priority"][0], [64, 64])
            for n in (256, 1024):
                self.assertEqual(d[f"uniform-{n}"]["priority"][0], vals)
        for k in ("smooth-four", "smooth-all", "smooth-width"):
            self.assertLess(read("stability")["cases"][k]["maximum"], -1e-8)

    def test_coherent_wide(self):
        comparison = read("conflict")
        d = comparison["coherent"]["all"]
        self.assertEqual(len(d["labels"]), 442)
        self.assertEqual(len(d["weights"]), 34)
        self.assertAlmostEqual(d["shared"], 0.01985214321578)
        self.assertEqual(sum(d["fractions"][1:5]), 0.0)
        self.assertLess(max(map(abs, d["signed"])), 1.0)
        self.assertEqual(d["details"]["priority"][:3], [[64, 64], [64, 64], [56, 55]])
        self.assertLess(comparison["coherent"]["one"]["maximum"], -1e-8)
        t = comparison["tests"]["only54"]
        self.assertLess(t["maximum"], -1e-8)
        self.assertEqual(len(t["edges"]), 35)
        self.assertEqual(
            {(n, i) for e, n, i, h, w in t["edges"] if e == 54},
            {(34, 0), (34, 13), (36, 11), (36, 12)},
        )
        self.assertTrue(
            all(e in (0.0, 0.01, 0.025, 54) for e, n, i, h, w in t["edges"])
        )
        self.assertEqual(len(comparison["readings"]), 25)
        b = read("audit")["results"]["coherent-442"]["beams"]
        self.assertLess(b["12-107"]["rev"], 2.0)
        for n in (34, 36):
            self.assertEqual(b[f"{n}-54.4"]["priority"]["passes"], 64)
        q = read("confirm")
        self.assertEqual(q["code"], sha(Path(__file__).with_name("flight_check.py")))
        for parent in ("origin", "conflict"):
            self.assertEqual(q[parent], sha(receipt(parent)))
        self.assertLess(max(q["stats"].values()), 2e-9)
        self.assertEqual(q["results"]["triplet"]["priority"], d["details"]["priority"])
        self.assertFalse(q["results"]["uniform-1024"]["priority"][:2] == [[64, 64]] * 2)

    def test_distance_sensitivity(self):
        a = read("resonance")
        self.assertEqual(a["conflict"], sha(receipt("conflict")))
        self.assertEqual(
            a["code"], sha(Path(__file__).with_name("flight_resonance.py"))
        )
        self.assertEqual(a["fit"], read("hosts")["files"]["203.npz"]["fit"])
        self.assertEqual(a["shifts"][:3], [0, -1, 1])
        for z in a["targets"].values():
            self.assertAlmostEqual(z["crossing"][0], 54.39438272, places=7)
            self.assertEqual(z["passes"][0][:2], [64, 64])
            self.assertLess(z["signed"][1][1][63], -1.0)
        self.assertLess(a["targets"]["36"]["signed"][2][0][68], -1.0)
        self.assertEqual(
            read("confirm")["results"]["uniform-1024"]["priority"][:2],
            [[59, 56], [58, 55]],
        )
