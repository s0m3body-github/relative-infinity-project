"""Preserve the two optical calibrations even when a wider interval is used."""

import copy
from math import pi
import unittest

from simulator import parity, evidence
from quantum.electron_current.collision_light.response.prompt_light import (
    adjudication as a,
)


class AbsoluteScale(unittest.TestCase):
    def test_intervals_and_signed_evidence(self):
        lo, hi = a.interval()
        self.assertAlmostEqual(lo, 0.678 * pi * 0.9)
        self.assertAlmostEqual(hi, 3.03)
        for x, name in [
            (lo, "james"),
            (hi, "williams"),
            (2.45, "gap"),
            (1.916, "outside"),
            (3.031, "outside"),
        ]:
            score = a.score(x)
            self.assertEqual(score["support"], name)
            self.assertEqual(score["inside"], name != "outside")
            self.assertAlmostEqual(score["minus_james"], x - 0.678 * pi)
            self.assertAlmostEqual(score["minus_williams"], x - 2.79)
        with self.assertRaises(ValueError):
            a.score(float("nan"))

    def test_long_scan_reductions_have_different_support(self):
        r = a.evidence()
        self.assertAlmostEqual(r["unsupported_gap"], 0.207, places=5)
        self.assertEqual(
            [x["support"] for x in r["long_reductions"].values()], ["james", "gap"]
        )
        self.assertGreater(r["long_relative_spread"], 0.11)

    def test_only_reviewed_rows_change_and_original_failures_remain(self):
        reports = [evidence.evaluate(case=k)[0] for k in a.CASES]

        def summary(reports):
            result = parity.assess(reports, "ideal")
            return [r for r in result["targets"] if r["status"] == "merged"]

        rows = summary(reports)
        self.assertEqual({(r["case"], r["scope"]) for r in rows}, set(a.WORKING))
        self.assertEqual(len(rows), 2)
        for r in rows:
            self.assertFalse(r["candidate"])
            self.assertTrue(r["reference"])
            self.assertEqual(r["original_status"], "open")
            self.assertEqual(r["absolute_scale"]["standard"]["support"], "williams")
        for change in ("missing", "changed", "outside"):
            new = {t["case"]: copy.deepcopy(t) for t in reports}
            if change == "missing":
                new.pop(a.OPTICAL)
            elif change == "changed":
                new[a.PAIR]["independent_williams_test"]["printed_two_sd"] += 0.01
            else:
                new[a.MATERIAL]["comparison"]["points"][0]["hajduch"] = 1.7
            self.assertEqual(len(summary(list(new.values()))), int(change == "outside"))
