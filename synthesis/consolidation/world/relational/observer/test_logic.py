import unittest

from . import logic as c


class Crossing(unittest.TestCase):
    def test_exact(self):
        for stop in (False,True):
            self.assertFalse(c.exhaust(17,stop)["flags"])

    def test_invariant(self):
        self.assertLess(c.contraction()["new"],.001)

    def test_return(self):
        for i in (0,127,310,352):
            self.assertFalse(c.repeat(i,36,1)["flags"])

    def test_exchange_alias(self):
        self.assertEqual(c.selection.adverse()["patterns"],[[0],[85]])
