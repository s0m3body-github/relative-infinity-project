"""External predictions, including adverse preparations."""
from itertools import product
from unittest import TestCase
from . import writer as w


class Writer(TestCase):
    def test_constant_and_transient(self):
        for word, size in (("0",1),("11111",1),("011111",2),("01010",2),("001001",3)):
            self.assertEqual(w.minimal(word)["states"],size)
        with self.assertRaises(ValueError):
            w.minimal("")

    def test_all_short_outputs_against_enumerated_loops(self):
        for n in range(1,10):
            for word in map("".join,product("01",repeat=n)):
                a = w.minimal(word)
                self.assertEqual(a["states"],w.enumerate_loops(word))
                self.assertTrue(a["replay"])

    def test_more_than_one_moving_residue(self):
        self.assertEqual(w.suffixes("110001")["pairs"],15)
        self.assertEqual(w.suffixes("1010")["missing"],[2])

    def test_two_unknown_gains(self):
        self.assertGreater(w.calculation(108,1)[0],1/24)
        self.assertLess(w.calculation(108,107/108)[0],1/24)
        self.assertAlmostEqual(w.effective("irr"),2**-.5,places=14)

    def test_same_calibration_next_cycle(self):
        for n in (0,1,6,9,17):
            self.assertAlmostEqual(w.calculation(n,1)[0],w.calculation(n+18,1)[0],places=11)
