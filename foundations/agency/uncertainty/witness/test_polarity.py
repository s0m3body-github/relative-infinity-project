from unittest import TestCase
from . import polarity as p


class Sign(TestCase):
    def test_limit(self):
        for name,count in (("fixed",304),("fresh",0),("tape",0),("short",1)):
            self.assertEqual(p.resolve(name,15)["checks"],count)

    def test_body(self):
        row = p.resolve("body",15)
        self.assertTrue(row["launch"][0] and row["returned"][0])
        self.assertGreater(row["checks"],299)

    def test_hidden(self):
        row = p.resolve("fresh",15)
        self.assertFalse(any(row["launch"]+row["returned"]))
        self.assertEqual(p.resolve("fixed",0)["checks"],0)
