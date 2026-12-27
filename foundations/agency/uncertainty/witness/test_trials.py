import unittest
from . import trials as t


class Count(unittest.TestCase):
    def test_none(self):
        a,b = t.budget("any",20),t.budget("sum",20)
        self.assertLess(a["trials"],b["trials"])
        self.assertLess(a["tail"],.05)
        self.assertGreater(a["prior"],.05)

    def test_timing(self):
        self.assertEqual(t.announced(True),[1.,1.])
        self.assertEqual(t.announced(False),[1.,1/128])
