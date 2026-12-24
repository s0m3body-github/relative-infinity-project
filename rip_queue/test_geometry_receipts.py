"""Regression checks on the complete spatial-envelope calculations."""

from pathlib import Path
import json
import unittest
import numpy as np
from .data import sha
from . import geometry_crossing as cross
from . import geometry_all as ga
from . import geometry_score as gs
from . import geometry_probe as probe
from . import geometry_attribution as attr


def path(key):
    return Path("repo/continuity") / f"hydrogen-geometry-{key}.json"


def read(key):
    return json.loads(path(key).read_bytes())


class Archived(unittest.TestCase):
    def test_links(self):
        for k, code in [
            ("screen", gs),
            ("continuous", gs),
            ("line", cross.gl),
            ("crossing", cross),
            ("attribution", attr),
            ("price", ga.pr),
            ("transfer", probe.gt),
            ("replay", probe.gt),
            ("probe", probe),
        ]:
            self.assertEqual(read(k)["code"], sha(code.__file__))
        for k, field, parent in [
            ("crossing", "line", "line"),
            ("attribution", "line", "line"),
            ("price", "screen", "screen"),
            ("transfer", "screen", "screen"),
            ("replay", "screen", "price"),
            ("probe", "replay", "replay"),
        ]:
            self.assertEqual(read(k)[field], sha(path(parent)))
        self.assertEqual(read("crossing")["beam"], sha(cross.gd.gb.__file__))
        self.assertEqual(read("attribution")["detector"], sha(cross.gd.__file__))
        self.assertEqual(
            read("price")["inputs"]["geometry_joint.py"], sha(ga.pr.gj.__file__)
        )
        self.assertEqual(
            read("screen")["inputs"]["geometry_paths.py"], sha(gs.gp.__file__)
        )
        self.assertEqual(
            read("continuous")["inputs"]["geometry_profile.py"], sha(gs.g.__file__)
        )

    def test_screen(self):
        s = read("screen")
        self.assertEqual(s["size"], 30636)
        self.assertLess(s["defect"], 2e-12)
        self.assertLess(s["replay"], 2e-9)
        self.assertEqual(s["prior"]["passes"], 23)
        for k in gs.gp.FAMILIES:
            for tag in ("all", "separate"):
                t = s["cases"][tag + "-" + k]
                self.assertLess(t["maximum"], -1e-6)
                self.assertLessEqual(t["best"], 25)
        b = read("transfer")
        self.assertEqual(
            sorted(v["report"]["controls"] for v in b["results"].values()),
            [101, 119, 130, 132],
        )
        self.assertLess(b["errors"]["signed"], 3e-9)
        cont = read("continuous")
        for t in cont["trials"].values():
            self.assertLess(t["maximum"], 0.0)
        self.assertEqual(
            [x["priority"][0] for x in cont["cases"]["1024"]["families"].values()],
            [[35, 44], [33, 34], [41, 42], [60, 52]],
        )

    def test_control_loss(self):
        p = read("price")
        self.assertEqual(len(p["columns"]), 406)
        b = p["cases"]["boundary"]
        self.assertEqual(b["size"], 336996)
        self.assertLess(b["maximum"], -0.025)
        self.assertEqual(len(b["edges"]), 27)
        for k, t in read("replay")["results"].items():
            f = p["cases"][k]
            self.assertAlmostEqual(sum(w for _, w in f["weights"]), 1.0)
            self.assertLess(max(abs(np.array(f["full_signed"]))), 1.0)
            self.assertLess(t["full_change"], 3e-9)
            self.assertEqual(t["report"]["priority"][:3], [[64, 64]] * 3)
            self.assertLessEqual(t["report"]["controls"], 130)
        self.assertEqual(
            read("replay")["results"]["separate"]["report"]["spin_passes"], 22
        )

    def test_energy(self):
        line = read("line")
        self.assertEqual(len(line["energies"]), 198)
        a = read("attribution")
        self.assertLess(a["replay"], 1e-8)
        self.assertEqual(len(a["inputs"]), 20)
        ix = next(i for i, s in enumerate(a["specs"]) if s[1] == 39072 and s[-1] < 0)
        for n, r, passes in [(34, 2.134123, 50), (36, 1.654588, 52)]:
            key = f"{n}-54.3944"
            self.assertEqual(
                line["targets"][str(n)]["results"]["all"]["passes"].count(64), 1
            )
            t = read("crossing")["points"][key]
            self.assertEqual(len(t["direct"]["inputs"]), 113)
            self.assertEqual(t["direct"]["frozen"]["priority"]["passes"], passes)
            self.assertAlmostEqual(t["direct"]["frozen"]["prediction"][68], r, places=5)
            self.assertTrue(0.04 < t["impact"][68] < 0.05)
            self.assertEqual(len(t["sectors"]), 32)
            test = read("probe")["points"][key]
            self.assertEqual(t["direct"]["inputs"], test["inputs"])
            self.assertLess(test["results"]["separate"]["priority"]["passes"], 55)
            self.assertEqual(a["folds"][f"{n}-0.01"]["priority"]["passes"], 64)
            for u in (0.025, 0.05, 0.1, 0.2):
                v = a["comparisons"][f"{n}-width-{u}"]["68"]
                self.assertLess(v["y"][1], 1.92)
                self.assertAlmostEqual(v["y"][1] - v["y"][0], sum(v["terms"]))
                if u == 0.025:
                    self.assertGreater(v["terms"][ix], 0.0)

    def test_complete(self):
        from . import geometry_pair as pair
        from . import geometry_verify as verify
        from . import geometry_switch as switch
        from . import geometry_share as share

        t = read("all")
        self.assertEqual(t["code"], sha(ga.__file__))
        self.assertEqual(t["controls"]["geometry_controls.py"], sha(ga.gc.__file__))
        self.assertEqual(t["price"], sha(path("price")))
        self.assertLess(t["control_replay"], 1e-10)
        self.assertEqual(len(t["columns"]), 570)
        for key, field, mod in [
            ("pair", "pair", pair),
            ("switch", "switch", switch),
            ("share", "share", share),
        ]:
            v = read(key)
            self.assertEqual(v[field], sha(mod.__file__))
            self.assertEqual(v["panel"], sha(path("all")))
            self.assertEqual(v["control_digest"], t["control_digest"])
        for src, checked, beam in [
            ("all", "verify", "checkpoint"),
            ("pair", "minimal", "contrast"),
        ]:
            p = read(src)
            v = read(checked)
            self.assertEqual(v["verification"], sha(verify.__file__))
            self.assertEqual(v["screen"], sha(path(src)))
            self.assertEqual(v["code"], sha(probe.gt.__file__))
            self.assertEqual(read(beam)["replay"], sha(path(checked)))
            for key, record in v["results"].items():
                f = p["cases"][key]
                self.assertEqual(len(f["all_signed"]), 570)
                self.assertLess(max(map(abs, f["all_signed"])), 1.0)
                self.assertLess(record["full_change"], 3e-9)
                self.assertEqual(record["report"]["controls"], 154)
                self.assertEqual(record["report"]["priority"][:3], [[64, 64]] * 3)
                self.assertLess(max(map(abs, record["report"]["spin_signed"])), 1.0)
                for point in read(beam)["points"].values():
                    self.assertLess(point["results"][key]["prediction"][68], 1.92)
        p = read("pair")["cases"]
        self.assertEqual(len(p), 14)
        self.assertEqual(
            {k for k, t in p.items() if "weights" in t},
            {"faces-full-all", "extent-all"},
        )
        mix = p["faces-full-all"]["weights"]
        self.assertEqual(len(mix), 35)
        self.assertAlmostEqual(sum(w for z, w in mix if z // 61440 == 8), 0.09746485512)
        for z, w in mix:
            self.assertIn(z // 61440, (0, 8))
            law = ga.gp.rp.LAWS[z % 192]
            self.assertTrue(law[0] and law[4] != 3)
        m = read("share")["intervals"]
        self.assertEqual([(t["lo"], t["hi"]) for t in m], [(0.0, 0.5), (0.5, 1.0)])
        self.assertLess(max(t["maximum"] for t in m), -0.005)
        v = read("switch")["cases"]
        self.assertEqual(len(v), 42)
        self.assertLess(max(t["maximum"] for t in v.values()), -1e-4)

    def test_reserved_energy(self):
        from . import geometry_holdout as gh

        s = read("stress")
        self.assertEqual(s["stress"], sha(gh.st.__file__))
        self.assertEqual(s["panel"], sha(path("all")))
        self.assertEqual(len(s["columns"]), 698)
        self.assertLess(s["cases"]["faces"]["maximum"], -0.0009)
        t = s["cases"]["extent"]
        self.assertEqual(len(t["weights"]), 45)
        self.assertLess(max(map(abs, t["full_signed"])), 1.0)
        self.assertNotIn(54.3943, {c[0] for c in s["columns"]})
        h = read("holdout")
        self.assertEqual(h["holdout"], sha(gh.__file__))
        self.assertEqual(h["stress"], sha(path("stress")))
        self.assertLess(h["results"]["extent"]["full_change"], 3e-9)
        for n in (34, 36):
            p = h["points"][f"{n}-54.3944"]
            self.assertLess(p["change"], 2e-9)
            self.assertEqual(p["results"]["extent"]["priority"]["passes"], 64)
        z = h["points"]["36-54.3943"]["results"]["extent"]
        self.assertEqual(
            [j for j in gs.fs.km.ALL if abs(z["signed"][j]) > 1], [62, 63, 67]
        )
        self.assertTrue(all(z["signed"][j] < -1 for j in (62, 63, 67)))

    def test_triplet(self):
        from . import geometry_inputs as intervention

        a = read("drift")
        s = read("sector")
        z = read("inputs")
        self.assertEqual(a["holdout"], sha(path("holdout")))
        self.assertEqual(s["allocation"], sha(path("drift")))
        self.assertEqual(z["swaps"], sha(path("sector")))
        self.assertEqual(z["code"], sha(intervention.__file__))
        self.assertEqual(s["code"], sha(intervention.sector.__file__))
        self.assertEqual(a["code"], sha(intervention.sector.drift.__file__))
        for v in a["targets"]["36"].values():
            self.assertAlmostEqual(sum(v["terms"]), v["y"][1] - v["y"][0])
            self.assertEqual(intervention.sector.rule(a["specs"][v["largest"]]), 59516)
        t = s["tests"]["36"]
        self.assertEqual(t["largest"], "13")
        self.assertEqual(
            [k for k, v in t["swaps"].items() if v["passes"] == 64], ["13"]
        )
        self.assertEqual(t["swaps"]["13"]["label"], [1, 13])
        tests = z["tests"]["36"]
        self.assertEqual(len(tests), 8)
        for k, r in tests.items():
            self.assertEqual(r["passes"], 64 if "energy" in k else 61)
            self.assertLess(r["defect"], 1e-10)
            self.assertEqual(r["spectrum"]["label"], [18, 12])

    def test_both_targets(self):
        from . import geometry_compare as audit

        z = read("compare")
        self.assertEqual(z["code"], sha(audit.__file__))
        self.assertEqual(z["holdout"], sha(path("holdout")))
        self.assertEqual(z["watch"], sha(audit.watch.__file__))
        self.assertLess(max(v["difference"] for v in z["points"].values()), 1e-9)
        for n, miss in [(34, [62, 63]), (36, [62, 63, 67])]:
            r = z["points"][f"{n}-54.3943"]["results"]["extent"]
            self.assertEqual([j for j in gs.fs.km.ALL if abs(r["signed"][j]) > 1], miss)
        a = z["allocation"]["targets"]
        k = a["36"]["70"]["largest"]
        self.assertLess(abs(a["34"]["70"]["terms"][k]), 1e-5)
        self.assertLess(a["36"]["70"]["terms"][k], -0.073)
