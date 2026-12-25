"""Check the quantifiers for a shared time and a discarded history."""
import unittest
import numpy as np
from . import readout


class Readout(unittest.TestCase):
    def test_strict_contact_and_class_partition(self):
        x = np.zeros((3,33,2))
        y = x.copy()
        y[0,0,1] = 3
        y[2,1,1] = -2
        e = [1.]*3
        record = {"a_ppp":(x,e),"a_ppn":(y,e),"a_nnn":(x,e)}
        out = readout.separation(record)
        self.assertEqual(out["pairs"],2)
        self.assertEqual(out["full"]["margin"],1)
        self.assertEqual(out["last"]["margin"],0)
        self.assertIsNone(out["first_sample"])
        self.assertEqual(out["single"]["signed"],2.)

    def test_one_scalar_for_every_pair(self):
        x = np.zeros((2,33,2))
        y,z = x.copy(),x.copy()
        y[-1,0,1],y[-1,1,1] = 5,1
        z[-1,0,1],z[-1,1,1] = 5,8
        e = [0.,0.]
        record = {"a_pp":(x,e),"a_pn":(y,e),"b_np":(z,e)}
        out = readout.separation(record)
        self.assertEqual(out["full"]["margin"],5.)
        self.assertEqual(out["single"]["margin"],5.)
        self.assertEqual(out["first_sample"]["time"],2.)
