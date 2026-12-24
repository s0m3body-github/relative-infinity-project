"""The selected responses must be compared before and after the hypothetical folds."""

import unittest
from . import coherence_score as s


class Panel(unittest.TestCase):
    def test_sizes(self):
        for k, m in (("nominal", 398), ("ten", 526), ("all", 654), ("both", 910)):
            cols, pick = s.required(k)
            self.assertEqual(len(cols), m)
            self.assertEqual(len(set(pick)), m)
            self.assertEqual(sum(r[0] == 16.5 for r in cols), 60)
        self.assertEqual(s.complement([1, 3]), [0, 2, 4, 5, 6, 7])
