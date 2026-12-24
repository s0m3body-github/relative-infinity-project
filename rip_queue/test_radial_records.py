"""Recheck the signed detector records without the calculation workers."""

from importlib.util import find_spec
from pathlib import Path
import unittest
import json
import numpy as np
from . import screened_bound, coupled_bound
from .radial_receipt import sign
from .data import sha

ROOT = Path("repo/continuity")


def read(label):
    return json.loads((ROOT / f"hydrogen-radial{label}.json").read_bytes())


class Records(unittest.TestCase):
    def test_selected_fits_and_whole_beam_exclusions(self):
        d = read("")
        searches = d["searches"]
        self.assertEqual(
            sum(f["trials"] for g in searches.values() for f in g["folds"].values()),
            8224,
        )
        counts = [
            sum(r["priority"] for r in rows) for rows in d["measurements"].values()
        ]
        self.assertEqual(counts, [30, 12, 28, 11, 54, 23])
        self.assertEqual(searches["mixing"]["folds"]["all"]["eligible"], 42)
        self.assertEqual(searches["diagonal"]["folds"]["all"]["eligible"], 0)
        for tag, n in (("54.4", 535), ("pair", 885)):
            folds = [s["folds"][tag] for s in searches.values()]
            self.assertEqual(sum(f["eligible"] for f in folds), n)
            self.assertEqual(sum(f["withheld"]["also_pass"] for f in folds), 0)
        study = searches["reduction"]["folds"]
        for fold, count in (("all", 316), ("expanded", 463)):
            f = study[fold]
            self.assertEqual(len(f["winner"]["coefficients"]), 84)
            self.assertLess(f["full_J_change"], 1e-10)
            self.assertEqual(f["winner"]["training"]["passes"], count)
            for key, score in f["direct"].items():
                rows = d["measurements"][key.split("-")[1]]
                signed = [
                    sign(r, y) for r, y in zip(rows, score["predictions"], strict=True)
                ]
                np.testing.assert_allclose(signed, score["signed"], atol=1e-10)
                passed = sum(
                    abs(v) <= 1
                    for v, r in zip(signed, rows, strict=True)
                    if r["priority"]
                )
                self.assertEqual(passed, f["full_J_counts"][key])
                self.assertLess(score["flux_change"], 1e-12)
                self.assertLess(score["defect"], 1e-10)
        self.assertEqual(
            sum(
                n
                for k, n in study["all"]["full_J_counts"].items()
                if k.startswith("g2-")
            ),
            142,
        )
        self.assertEqual(
            sum(
                n
                for k, n in study["expanded"]["full_J_counts"].items()
                if k.startswith("12-")
            ),
            127,
        )
        for target, total in (("34-54.4", 30), ("36-54.4", 32)):
            folds = [f for name, f in study.items() if name.startswith("angle-")]
            self.assertEqual(len(folds), 16)
            used = [i for f in folds for i in f["withheld_row_indices"][target]]
            wanted = [
                i for i, r in enumerate(d["measurements"]["54.4"]) if r["priority"]
            ]
            self.assertEqual(sorted(used), wanted)
            self.assertEqual(
                sum(f["selected_held"][target]["passes"] for f in folds), total
            )

    @unittest.skipUnless(find_spec("flint"), "python-flint needed for interval bounds")
    def test_forward_bounds_including_all_coupled_channels(self):
        plain = read("-screened")
        mixing = read("-coupled")
        self.assertEqual(plain["inputs"], read("")["parents"]["inputs"])
        self.assertEqual(
            mixing["screened_sha256"], sha(ROOT / "hydrogen-radial-screened.json")
        )
        for atom in ("12", "34", "36", "g2"):
            basis = plain["targets"][atom]
            self.assertLess(basis["quadrature_error"], 1e-10)
            self.assertEqual(len(basis["names"]), 676)
            for multiplier in (1, 2):
                value = screened_bound.verify(basis, multiplier)
                self.assertAlmostEqual(
                    value, basis["bounds"][str(multiplier)], places=5
                )
                if multiplier == 1 or atom in ("34", "g2"):
                    self.assertLess(value, 7.35)
            record = mixing["targets"][atom]
            for i in range(3):
                value = coupled_bound.upper(basis, record["exits"], i)
                self.assertLess(value, 7.35)
                self.assertAlmostEqual(value, record["upper"][i], places=5)
