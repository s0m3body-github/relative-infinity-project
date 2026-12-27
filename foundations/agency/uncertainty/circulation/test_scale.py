from unittest import TestCase
from . import scale


class Multiplicity(TestCase):
    def test_map(self):
        for n in range(1,9):
            self.assertEqual(scale.table(n),list(scale.c.rows(n)))

    def test_signs(self):
        for n in (4,8):
            row = scale.search(n,0)
            self.assertTrue(row["ok"])
            row["weight"][0] = str(1<<110)
            self.assertFalse(scale.verify(n,list(map(int,row["weight"])))["ok"])
