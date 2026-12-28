import unittest
from .cadence_study import interpolate
from .rescore_study import newton, nearest


class RescoreTest(unittest.TestCase):
    def test_constant_linear_and_signed_halves(self):
        tables={x:[8,x,x+1,-x, -x-1] for x in range(52,69)}
        for rule in (interpolate,newton):
            for d in (1,3):
                self.assertEqual(rule(tables,67*64+32,d),[8,68,68,-68,-68])
                self.assertEqual(rule(tables,52*64+32,d),[8,52,54,-52,-54])

    def test_independent_minimum(self):
        banks=[[(11,[2,3]),(12,[2,3])],[(17,[2,5])]]
        self.assertEqual(nearest(banks,[2,5],1,[1]),[1,2,[2,11],[0,17]])
        self.assertEqual(nearest(banks,[2,5],0,[0]),[None,0,[0,11],[0,17]])
