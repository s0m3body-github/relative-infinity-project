import unittest
import numpy as np
from . import judgment as j


class TestReports(unittest.TestCase):
    def test_intercept_and_sign(self):
        x = np.ones((8, 1))
        self.assertAlmostEqual(j.fit(x, np.array([0, 1]*4), 4)[0], 0)
        self.assertGreater(j.fit(x, np.ones(8), 4)[0], 0)
        self.assertAlmostEqual(j.loss(np.zeros(8), np.ones(8)).mean(), 1)

    def test_known_balance(self):
        self.assertEqual(j.balance([0, 1, 1, 0]), [0, 1/3, 0, -1])

    def test_current_confidence_hidden(self):
        data = np.array([[i%2, i%3==0, 1+(i%4), 60] for i in range(60)], float)
        x, y, _ = j.design(data, 0, "main")
        data[34, 2] += 1
        z, _, _ = j.design(data, 0, "main")
        self.assertTrue(np.array_equal(z[:34], x[:34]))
        self.assertFalse(np.array_equal(z[34], x[34]))
        self.assertEqual(len(y), 59)

    def test_archive(self):
        for key in j.NAMES:
            people = j.source(key)
            self.assertEqual(len(people), 110)
            for pair in people:
                self.assertEqual([len(x) for x in pair], [j.SIZE[key]]*2)

    def test_no_training_leak(self):
        data = j.source("first")[0]
        changed = [a.copy() for a in data]
        for a in changed:
            a[30:, 1] = 1-a[30:, 1]
        for mode in ("main", "lag2", "shuffle0"):
            def train(pair):
                x, y, sel, _ = j.combine(pair, mode, 11)
                return x[sel], y[sel]
            for a, b in zip(train(data), train(changed)):
                self.assertTrue(np.array_equal(a,b))
