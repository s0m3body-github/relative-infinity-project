import unittest

from .sweep_study import GRID, FINE, NEW, audit


class SweepTest(unittest.TestCase):
    def test_intersection(self):
        keys=GRID+FINE+NEW
        self.assertEqual(len(keys),192)
        self.assertEqual(len(set(keys)),192)
        rows={k:dict(readings={s:dict(left=[1.,-1.],right=[0.,0.]) for s in ("99","100","101")},
                     linear=[1.,-1.]) for k in keys}
        self.assertEqual(audit(rows)["common"],128)
        for k in ("64_1689_-74","128_1689_-74"):
            rows[k]["readings"]["100"]["left"][0]=.49
        rows["96_1689_-74"]["readings"]["101"]["left"][1]=1.
        out=audit(rows)
        self.assertEqual(out["common"],126)
        self.assertEqual(out["persistent"],[["64_1689_-74",0]])
        self.assertEqual(len(out["changed"]),2)
