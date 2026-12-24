"""Independent first moments of the two link operators."""
import unittest
from . import instrument as m


class Instrument(unittest.TestCase):
    def test_commutator(self):
        for i in range(3):
            r = m.crosscheck(i)
            self.assertLess(r["factor"],1.e-12)
            self.assertLess(r["wave"],1.e-12)
            self.assertGreater(r["omitted"],.01)

    def test_previous_convention(self):
        for i in range(3):
            self.assertLess(m.old_error(i),1.e-12)
