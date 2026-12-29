import unittest
from . import readout as r


class Timing(unittest.TestCase):
    def test_answer(self):
        self.assertEqual(r.required('M', 'CF', 'F'), 1)
        self.assertEqual(r.required('M', 'CF', 'X'), 0)
        self.assertEqual(r.required('C', 'CF', '2'), 1)
        self.assertEqual(r.required('C', 'CF', '5'), 0)

    def test_mask(self):
        line = dict(Task1='2', Task2='1', IRT='must never be parsed')
        self.assertIsNone(r.report(line, False))
        with self.assertRaises(ValueError):
            r.report(line, True)

    def test_contrast(self):
        cells = {('CM', 2): 5, ('CM', 6): 15, ('MC', 2): 300, ('MC', 6): 303}
        self.assertEqual(r.contrast(cells), 7)
        cells['MC', 6] = 310
        self.assertEqual(r.contrast(cells), 0)

    def test_centered(self):
        self.assertEqual(r.fit([[(1, 21), (2, 22)], [(4, -6), (7, -3)]]), 1)
        self.assertEqual(r.fit([[(3, 10), (4, 9)]]), 0)
        self.assertEqual(r.fit([[(1, 5), (1, 6)]]), 0)
