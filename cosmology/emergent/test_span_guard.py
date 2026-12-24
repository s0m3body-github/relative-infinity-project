"""An increasing endpoint does not imply a monotone history."""
from .test_return_span import Interval
from . import span_guard as q
import unittest


class Growth(unittest.TestCase):
    def test_net(self):
        rows = [dict(long=[1.,2.,3.,2.8,4.],crossings=[16,32,48]) for _ in range(3)]
        v = q.net(rows,4)
        self.assertEqual(v["falls"],[1,1,1])
        self.assertTrue(v["positive"])
        rows[0]["long"][-1] = 1.1
        self.assertFalse(q.net(rows,4)["positive"])
