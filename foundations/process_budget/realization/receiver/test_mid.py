from unittest import TestCase
from . import reserve


class Mid(TestCase):
    def test_isolation(self):
        self.assertEqual(len(reserve.MID),16)
        self.assertEqual(sorted(reserve.MID+list(range(208,241,2))),list(range(208,241)))

    def test_incomplete(self):
        with self.assertRaises((KeyError,ValueError)):
            reserve.review({})
