"""Reconstruct the distance comparison from the earlier, sealed reaction replay."""
from collections import Counter
import json
from pathlib import Path
import unittest

from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import matched as m
from .. import more

HERE = m.s.HERE
OLD = json.loads((HERE/"selection.json").read_bytes())["results"]
NEW = json.loads((HERE/"matched.json").read_bytes())


class FixedInputs(unittest.TestCase):
    def test_distance_from_the_previous_two_preparations(self):
        record = NEW["results"]["distance"]
        grid = m.delay.table("galaxy.csv")
        self.assertEqual(len(record["scans"]), 15)
        self.assertEqual(set(NEW["markers"]), {"neither"})
        for prep in m.r.PREPS:
            def saved(kind):
                return OLD[kind]["results"][prep]["replacements"]["j1757-crossing-delay"]
            direct, stored = saved("direct"), saved("stored")
            self.assertTrue(direct["passed"] and stored["passed"])
            self.assertEqual(direct["digest"], stored["digest"])
            p, = direct["points"]
            self.assertEqual((p["observed"], p["observed_se"]), (-5282., 2.))
            baseline = m.delay.sightline()["markers"]["NE2025"]["external_fs"]
            counts = Counter()
            for scan in record["scans"]:
                for line, label in zip(grid, scan["decisions"], strict=True):
                    change = m.delay.kinematic(line, scan["field"], scan["motion"])-baseline
                    def inside(rate):
                        return abs(rate+change-p["observed"]) <= 2*p["observed_se"]
                    gr = inside(p["standard"])
                    self.assertEqual(gr, inside(p["reduced"]))
                    memory = inside(stored["points"][0]["reduced"])
                    self.assertEqual(label, (("neither", "stored_only"), ("gr_only", "both"))[gr][memory])
                    counts[label] += 1
            self.assertEqual(dict(counts), NEW["distance"])
            self.assertEqual((counts["gr_only"], counts["stored_only"]), (114, 86))
            primary = record["scans"][0]["examples"]
            self.assertEqual(primary["gr_only"]["kpc"], 16.5)
            self.assertEqual(primary["stored_only"]["kpc"], 13.4)

    def test_projected_axis_in_the_previous_instrument(self):
        for key, decisions in (("upper", (True, False)), ("lower", (False, True)),
                               ("centre", (True, True)), ("nominal", (False, False))):
            row = NEW["results"][key]
            a, x, days, e, tilt = m.b.AXES
            x = row["axes"][1]
            self.assertLess(abs(x-float(m.b.AXES[1])), float(2*m.b.AXIS_SD[1]))
            axes = a, x, days, e, tilt
            rates = m.b.double_reference(*axes), more.projected(axes)
            self.assertEqual(tuple(abs(y+1.247782) <= 2*.000079 for y in rates), decisions)
            for k, y in zip(("standard", "stored"), rates, strict=True):
                self.assertAlmostEqual(row["prediction"][k], y, delta=1.e-10)


if __name__ == "__main__":
    result = unittest.TextTestRunner().run(unittest.defaultTestLoader.loadTestsFromTestCase(FixedInputs))
    if not result.wasSuccessful():
        raise ArithmeticError("lost matched calibration")
    files = [Path(__file__), HERE/"matched.json", HERE/"selection.json", HERE.parent/"more.py"]
    evidence("summary", dict(tests=result.testsRun, preparations=m.r.PREPS,
                             decisions=NEW["distance"], sources={p.name: sha(p) for p in files}))
    verdict("diagnostic")
