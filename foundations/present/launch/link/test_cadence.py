import unittest
from .cadence_study import evaluate, interpolate, score


class CadenceTest(unittest.TestCase):
    def test_interpolation(self):
        tables = {x:[(x-60)**3*64] for x in range(52,69)}
        self.assertEqual(interpolate(tables,52*64+32,3),[-27000])
        self.assertEqual(interpolate(tables,68*64,3),[32768])
        self.assertEqual(interpolate(tables,60*64,1),[0])

    def test_cross_age_tie(self):
        a,b = [(10, [2,3])],[(20, [2,5])]
        self.assertIsNone(score([a,b],[2,4],0,[0,1])[0])
        self.assertEqual(score([a,b],[2,5],1,[0,1])[:2],[1,2])

    def test_crossings(self):
        row=evaluate("16_1_224_full")
        self.assertLess(row["replay"],1e-9)
        self.assertEqual(len(row["values"][0]),17)
        self.assertEqual(row["flags"],[])
