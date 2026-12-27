from unittest import TestCase
from . import exact


class Check(TestCase):
    def test_control(self):
        for k,signal in ((43,True),(18,True),(34,False)):
            row = exact.pair(k)
            self.assertEqual(row["negative"],signal)
            self.assertEqual(row["signal"],signal)
            self.assertFalse(row["rotated_signal"])
            self.assertFalse(row["flags"])
