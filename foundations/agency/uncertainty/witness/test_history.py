import unittest
from . import history as h


class History(unittest.TestCase):
    def test_empty(self):
        self.assertIsNone(h.path("XIII","IIII",0,12))
        self.assertIsNone(h.path("IIII","XIII",0,12))

    def test_total(self):
        for axis in "XYZ":
            p = axis+"III"
            self.assertIsNotNone(h.path(p,"IIII",15,12))
            self.assertIsNotNone(h.path("IIII",p,15,12))
            self.assertIsNotNone(h.path(p,p,15,12))
