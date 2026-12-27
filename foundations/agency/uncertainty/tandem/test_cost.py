from unittest import TestCase
from . import cost


class MemoryCost(TestCase):
    def test_end(self):
        for n in range(2,6):
            row = cost.split(n,n-1)
            self.assertEqual(row["rank"],2)
            self.assertFalse(row["flags"])
        self.assertEqual(cost.split(3,1)["rank"],4)

    def test_limits(self):
        for d,k in ((0,4),(5,4),(6,3),(13,3),(14,2),(100,2)):
            row = cost.depth(d)
            self.assertEqual(row["number"],k)
            self.assertFalse(row["flags"])
