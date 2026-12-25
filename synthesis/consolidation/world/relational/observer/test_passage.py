import unittest
import numpy as np
from . import passage as p


class Flight(unittest.TestCase):
    def test_incoming_information(self):
        a,b = (p.prepare(p.CASES[k])[0] for k in ("below3","above318"))
        for k in (0,1,2,4):
            self.assertTrue(np.array_equal(a[k],b[k]))
        self.assertEqual(list(np.flatnonzero((a[3]!=b[3]).any(axis=1))),list(range(3,27,3)))

    def test_contacts(self):
        state,_ = p.prepare(p.CASES["above318"])
        self.assertEqual(len(state[0]),27)
        self.assertEqual(len(state[4]),26)
        self.assertTrue(np.all(state[3][4::3,2:4].real.sum(axis=1)==1.5))
        self.assertEqual(p.truth(p.CASES["above318"])["answer"],[0])
        self.assertEqual(p.truth(p.CASES["below318"])["answer"],[1])
