import unittest
from . import radius as q


class Radius(unittest.TestCase):
    def test_move_only_secondary(self):
        for row in q.DATA:
            self.assertIn(row["id"], q.ARCHIVE["inputs"])
            state = q.physical(row["theta_k2"])
            z = q.adjusted(row["theta_k2"], state[3] + 1.0e-6)
            new = q.physical(z)
            self.assertEqual(state[:3] + state[4:], new[:3] + new[4:])
            self.assertAlmostEqual(new[3], state[3] + 1.0e-6, places=14)

    def test_no_move_and_adverse_control(self):
        base = 0.014
        self.assertEqual(q.shift(base, lambda x: 1.0), base)
        self.assertIsNone(q.shift(base, lambda x: -1.0))
        x = q.shift(base, lambda x: x - 0.01403)
        self.assertGreaterEqual(x, 0.01403)
        self.assertLess(x - 0.01403, 1.0e-11)
        y = q.shift(base, lambda x: 0.01399 - x)
        self.assertLessEqual(y, 0.01399)
        self.assertLess(0.01399 - y, 1.0e-11)
