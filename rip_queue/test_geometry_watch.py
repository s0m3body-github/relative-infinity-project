"""Only publish complete new energies under a frozen fit and matching sector hashes."""

import unittest
from . import geometry_watch as g


class Watch(unittest.TestCase):
    def test_select_fit(self):
        v = g.merge(
            {
                "one": {"specs": [[2], [3]], "mix": {"a": [[0, 1.0]]}},
                "two": {"specs": [[1]], "mix": {"b": [[0, 1.0]]}},
            }
        )
        self.assertEqual(v["mix"], {"one-a": [[0, 1.0]], "two-b": [[2, 1.0]]})
        self.assertEqual(v["specs"], [[2], [3], [1]])
