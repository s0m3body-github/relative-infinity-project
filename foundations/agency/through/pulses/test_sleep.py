from unittest import TestCase
from math import comb
from .sleep import contrast, score, median_set, DE, WHITE, NE, UNKNOWN
from .sleep_study import overlap


class Sleep(TestCase):
    def test_matched(self):
        rows = [[(DE,3),(DE,1),(NE,1),(WHITE,0)],[(DE,0),(NE,1)],[(NE,2)],[(UNKNOWN,10)]]
        a = contrast(rows,{DE},{NE})
        self.assertEqual((a["pairs"],a["positive"],a["negative"],a["ties"]),(2,1,1,0))
        self.assertEqual(a["median"],0)
        self.assertEqual(a["p"],1)
        self.assertEqual(a["deletion"],[-1,1])
        self.assertEqual((a["high"],a["low"]),(3,3))
        self.assertEqual(a["auc"],4/9)
        self.assertEqual(contrast(rows,{DE,WHITE},{NE})["positive"],1)
        self.assertEqual(contrast(rows,{WHITE},{NE})["pairs"],1)

    def test_balanced_and_empty(self):
        self.assertIsNone(median_set([1,2]))
        result = median_set(list(range(20)))
        self.assertEqual(result["bounds"],[5,14])
        self.assertGreaterEqual(result["coverage"],.95)
        self.assertLess(1-2*sum(comb(20,k) for k in range(7))/2**20,.95)
        self.assertIsNone(contrast([],{DE},{NE})["auc"])

    def test_overlap(self):
        x = dict(source="x",signal="x",early="a",late="b",label=DE)
        y = dict(source="y",signal="y",early="d",late="e",label=NE)
        rows = {"one":{"cases":[x,y]}, "two":{"cases":[dict(x,label=NE)]},
                "three":{"cases":[dict(y,source="z",signal="z",early="f",late="g")]}}
        bad,people,sizes = overlap(rows)
        self.assertEqual((bad,people),({"x"},{"one","two"}))
        self.assertEqual(sizes["label_conflicts"],1)
        self.assertTrue(sizes["matched"])
        rows["two"]["cases"][0]["late"]="h"
        self.assertFalse(overlap(rows)[2]["matched"])

    def test_sign_units_and_reversal(self):
        chans = [[((n*i + i*i)//100)%307 for i in range(10000)] for n in (343,117,129,978)]
        meta = [["-100","100","-32768","32767"]]*4
        a,check = score(chans,meta)
        self.assertLessEqual(check,1e-12)
        b,_ = score([col[::-1] for col in chans],meta)
        self.assertEqual(a["reverse"],b["main"])
        self.assertIsNone(score([[0]*10000,*chans[1:]],meta)[0])
