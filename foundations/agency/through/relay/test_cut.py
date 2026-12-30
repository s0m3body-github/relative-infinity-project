from itertools import product
from unittest import TestCase

from .cut import changes, record, roles, run


class ReturnTests(TestCase):
    def test_arrival(self):
        for d in (1, 2, 5):
            self.assertEqual(run(1, 1, 2, 12, d), [0]*(2*d) + [1])

    def test_use_and_cancellation(self):
        # Gate bit 2*i+j is the output for input i,j.
        for gate, target in [(10, (1, 0, 0)), (6, (0, 1, 0)),
                             (12, (0, 0, 1)), (15, (0, 0, 0))]:
            for x in (0, 1):
                triple = record(x, 2, gate, 3)
                self.assertEqual(roles(*changes(*triple)), target)
                self.assertEqual(record(x, 2, gate, 3, 5), (0, 0, 0))

    def test_no_return(self):
        for remote, gate in product((0, 3), range(16)):
            self.assertEqual(changes(*record(1, remote, gate, 1))[0], 0)

    def test_binary_partition(self):
        for a, b, c in product(range(2), repeat=3):
            self.assertEqual(roles(*changes(a, b, c)),
                             (a != b == c, a == c != b, a == b != c))
        with self.assertRaises(ValueError):
            roles(1, 1, 1)
