import unittest


class Arrivals(unittest.TestCase):
    def test_projection(self):
        from .arrivals import project
        import numpy as np

        d = np.array([[1.0, -1.0, -3.0], [1, 1, 1], [1, -1, -1], [1, 1, 3]])
        y = d @ np.array([4.0, 1.0, 3.0])
        q = project(d, y, np.ones(4))
        np.testing.assert_allclose(q["estimate"], [4, 1, 3], atol=1e-10)
        self.assertAlmostEqual(q["conditional"][1], 7)
        self.assertAlmostEqual(q["shift"][1], 2)
        with self.assertRaises(ValueError):
            project(d * 0, y, np.ones(4))

    def test_derivative(self):
        from .arrivals import verified
        import numpy as np

        col = np.array([0.3, -1.2])
        for raw in [col, col / 4.92549094764e-6]:
            np.testing.assert_allclose(verified(raw, col, col), col)
        np.testing.assert_allclose(verified(col / 0.606, col, col, 0.606), col)
        with self.assertRaises(ValueError):
            verified(-col, col, col)
        with self.assertRaises(ValueError):
            verified(col, col * 0.9, col)

    def test_bias(self):
        from . import archive
        import numpy as np

        d = archive.PROFILES["main"]
        self.assertEqual(d["count"], 23627)
        self.assertAlmostEqual(d["fixed"][0], 3587.2, delta=0.4)
        self.assertAlmostEqual(d["error"][1], 0.00926, delta=0.0001)
        self.assertAlmostEqual(d["bias"][0], -1.05, delta=0.01)
        self.assertLess(archive.stat(np.array([d["center"]]), d)[0], 1e-10)
        self.assertAlmostEqual(
            d["fixed"][0], d["center"][0] + d["center"][1] * d["bias"][0]
        )
        with self.assertRaises(ValueError):
            archive.reduce([])
