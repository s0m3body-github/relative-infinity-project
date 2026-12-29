import unittest

from . import exact


class Sharp(unittest.TestCase):
    def test_ring_and_signs(self):
        r, t, h = exact.R, exact.T, exact.H
        self.assertEqual(h * h, 10 - 2 * t)
        self.assertEqual((h * t * r) ** 2, 100 - 20 * t)
        self.assertEqual((2 * t - 5).sign(), -1)
        self.assertEqual((r * t * h).sign(), 1)
        self.assertEqual((h * h - 10 + 2 * t).sign(), 0)

    def test_infeasible_at_a_smaller_value(self):
        q = exact.state()
        self.assertGreater(exact.floor(q).sign(), 0)
        self.assertTrue(exact.validate(q, exact.hint(q))["verified"])
        with self.assertRaises(ValueError):
            exact.validate(q, dict(columns=[], faces=[]))


if __name__ == "__main__":
    unittest.main()
