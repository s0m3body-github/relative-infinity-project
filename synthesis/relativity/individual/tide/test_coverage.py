"""Protect the distinction between retained failures, coverage and prediction."""
import json
import unittest
from . import coverage as c


class Coverage(unittest.TestCase):
    def test_inherited_geometry_required(self):
        r = c.read("result.json")
        self.assertTrue(c.brown_pass(r))
        r["inputs_by_calibration"]["inherited"] = r["inputs_by_calibration"]["central"]
        self.assertFalse(c.brown_pass(r))
        for key,bad in (("spin",1),("masses",[.275,.52]),("share",.06)):
            x = c.read("result.json")
            x["original"]["original"]["prior_prompt_witness"][key] = bad
            self.assertFalse(c.brown_pass(x))

    def test_no_dropped_counterexamples_or_conditional_promotions(self):
        for key,bad in (("eight",False),("eleven_possible",True),("zero_pass",False)):
            x = c.read("result.json")
            x["inputs_by_calibration"]["inherited"]["bounds"][key] = bad
            self.assertFalse(c.brown_pass(x))
        rows = json.loads(c.original.LEDGER.read_bytes())["preparations"]["ideal"]["targets"]
        view = c.resolve(rows,False,False)
        self.assertEqual(len(view["unresolved"]),2)
        closed = c.resolve(rows,True,True)
        self.assertFalse(closed["unresolved"])
        self.assertEqual(closed["by_scope"]["case"],{"direct":49,"replacement":13})
        self.assertEqual(closed["by_scope"]["calibration"],{"conditional":1})
        self.assertEqual(len([v for v in closed["entries"] if v["status"]=="open"]),2)

    def test_timing_band_changes_do_not_count(self):
        x = c.read("result.json")
        x["original"]["survey"][0] -= 1.e-6
        self.assertFalse(c.brown_pass(x))
        x = c.read("result.json")
        x["inputs_by_calibration"]["central"]["bounds"]["zero_pass"] = True
        self.assertFalse(c.brown_pass(x))
