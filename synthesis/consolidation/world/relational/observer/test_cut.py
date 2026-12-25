import unittest
from . import cut as c


class Coverage(unittest.TestCase):
    def test_scale(self):
        self.assertEqual(c.offset(0,1),c.Z*15//100)
        self.assertEqual(c.offset(180,1),c.Z*35//100)
        self.assertEqual(c.offset(90,1),c.Z//4)

    def test_two_ends(self):
        for j in (1,9,352):
            low,slope = c.transition(j)
            self.assertEqual(int(low[j-1]),0)
            self.assertEqual(int(low[j]+2*slope[j]),0)
            self.assertEqual(int(low[j-1]+2*slope[j-1]),2)

    def test_changing_outcome(self):
        self.assertFalse(c.end()["flags"])
