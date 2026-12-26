from copy import deepcopy
from unittest import TestCase
from . import recheck as r


class Recheck(TestCase):
    def test_changes_rejected(self):
        for label in ("kernel","dual","n"):
            x = deepcopy(r.get("measurements")["results"]["count-40-1-0"])
            if label=="kernel":
                x[label][0][0] = -1
            if label=="dual":
                x[label] = [0]*12
            if label=="n":
                x[label] += 1
            with self.assertRaises((ValueError,ArithmeticError)):
                r.count_pair("40",1,0,x)

    def test_complete_table(self):
        with self.assertRaises(ValueError):
            r.require_keys({"40":None},("40","40b"))
