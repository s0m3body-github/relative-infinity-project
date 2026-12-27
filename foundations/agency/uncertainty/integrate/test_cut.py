from unittest import TestCase
from . import cut


class TestDivision(TestCase):
    def test_odd(self):
        for n in range(1,5):
            direct = cut.verify(n)
            self.assertEqual(direct["least"],-.25 if n==4 else 0.)

    def test_bound(self):
        row = cut.bound(4)
        self.assertLess(row["upper"],row["joint"])
        self.assertGreaterEqual(row["upper"],row["short"])
