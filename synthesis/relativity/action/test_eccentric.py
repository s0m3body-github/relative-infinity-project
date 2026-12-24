import unittest
import numpy as np
from . import eccentric as e, singha as fig


class Eccentric(unittest.TestCase):
    def test_contours(self):
        for j in range(3):
            score = fig.classify(
                np.array([5.0, -4.0, 12.0]), np.array([3592.5, 3593.0, 3592.5]), j
            )
            self.assertEqual(list(score), [1, -1, -1])
        self.assertEqual(fig.classify(np.array([0.0]), np.array([3586.0]), 2)[0], 1)

    def test_orientations(self):
        for solution in range(1, 5):
            p = e.grid(solution, 3)
            q = e.solve(p, "reference", lambda m: 1.39 + 0 * m, "reference")
            self.assertTrue(np.all(q["eps"] * (1 if solution % 2 == 0 else -1) > 0))
            self.assertLess(abs(q["second"][-1] - 0.00033111), 3e-7)
            self.assertTrue(
                np.all(q["inclination"] < 90)
                if solution < 3
                else np.all(q["inclination"] > 90)
            )
            if solution in (2, 4):
                self.assertLess(
                    abs(q["drag"][-1] - (-0.00024 if solution == 2 else -0.00019)),
                    0.00004,
                )
            self.assertLess(abs(q["theta"][-1] - 8.7), 0.3)
            np.testing.assert_allclose(q["observed"], q["theta"] - q["eps"])
            self.assertLess(max(abs(q["x_error"])), 1e-12)

    def test_grid(self):
        row = e.packet("stress", "smooth", 120, 2, size=512, steps=17)
        m = row["models"]["alternate"]
        self.assertTrue(m["match98"] > 0)
        self.assertTrue(m["table"] >= m["match98"])
        self.assertTrue(m["adverse"] < m["table"])
        with self.assertRaises(ValueError):
            e.reduce([])
