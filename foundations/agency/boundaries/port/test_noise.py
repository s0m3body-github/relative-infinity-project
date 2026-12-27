from unittest import TestCase
from . import noise as e


class Disturbance(TestCase):
    def test_fair(self):
        for n in (4,6,8):
            row = e.passive(n)
            self.assertEqual(row["ranks"],[2*n-4,2*n-2])
            self.assertEqual(row["success"],[7,8])
            self.assertFalse(row["flags"])

    def test_fault(self):
        for n in (4,6,8):
            row = e.fault(n,8)
            self.assertEqual(row["wrong"],0)
            self.assertGreater(row["double_hit"],0)
            self.assertFalse(row["flags"])
