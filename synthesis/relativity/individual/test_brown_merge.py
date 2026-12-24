"""Only a few continuous diagnostics may round differently on another CPU."""
import copy
import unittest
from . import brown


class Reduction(unittest.TestCase):
    def test_rounding_does_not_change_the_decision(self):
        row = dict(eight=[-10.,-3.],eleven_minimum=28.,eleven_threshold=19.,
                   survey=[-9.5,-8.4],fixed={"trial":{"577":[dict(both=True,spin_intersection=[.1,.9])]}})
        other = copy.deepcopy(row)
        other["eight"][0] += 1e-14
        other["fixed"]["trial"]["577"][0]["spin_intersection"][0] += 1e-15
        self.assertEqual(len(brown.compare_preparations(row,other)),2)
        for key,val in (("survey",[-9.5,-8.4+1e-14]),("eleven_threshold",19.00000000000001),
                        ("eleven_minimum",28.00001),("eight",[-10.]),("fixed",{})):
            with self.assertRaises(ValueError):
                brown.compare_preparations(row,{**row,key:val})
        for key,val in (("both",False),("both",1),("spin_intersection",None),
                        ("spin_intersection",[.1,.9+1e-8])):
            changed=copy.deepcopy(row)
            changed["fixed"]["trial"]["577"][0][key]=val
            with self.assertRaises(ValueError):
                brown.compare_preparations(row,changed)
