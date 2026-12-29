from itertools import product
import unittest

from .cell import compile_clock, read, LETTERS


class Clocked(unittest.TestCase):
    def test_from_a_single_blank(self):
        for letter in LETTERS:
            mapping = {"".join(word): word.count(letter) % 2 for word in product(LETTERS, repeat=4)}
            table, sizes = compile_clock(mapping)
            self.assertEqual(sizes, [1, 2, 2, 2, 2])
            self.assertEqual({w: read(table, w) for w in mapping}, mapping)

    def test_no_information(self):
        mapping = {"".join(word): 0 for word in product(LETTERS, repeat=4)}
        self.assertEqual(compile_clock(mapping)[1], [1]*5)
