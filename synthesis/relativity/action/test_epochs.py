import unittest
import numpy as np
from . import epochs as e


class Transfer(unittest.TestCase):
    def test_calendar(self):
        self.assertEqual(round(e.DAYS / e.P), 8200)
        q = e.signed(-5285.0)
        self.assertTrue(all(abs(v) < 2 for v in q.values()))
        self.assertGreater(abs(e.signed(-5282.0)["prior_rate"]), 2)
        self.assertGreater(abs(e.signed(-5294.0)["rate"]), 2)
        self.assertAlmostEqual(q["prior_period"], -0.255, delta=0.003)
        self.assertLess(abs(q["prior_longitude"] + 0.76), 0.05)

    def test_footprint(self):
        x = e.sky()
        self.assertEqual(x.shape, (15, 404))
        self.assertAlmostEqual(x[0, -2], -20.32798, places=4)
        self.assertEqual(
            e.segments(np.array([1, 0, 1, 1, 0], bool)), [[0, 0], [0.1, 0.15]]
        )
        m = e.compatible(np.array([-5274.0]), x)
        self.assertFalse(m[0, -3:].any())
        self.assertTrue(m[0, 277])
        self.assertFalse(e.compatible(np.array([]), x).any())

    def test_geometry(self):
        d = e.packet("stress", "smooth", 120, size=512, steps=17)
        self.assertEqual(len(d["models"]), 20)
        self.assertEqual(d["models"]["alternate/1"]["accepted"], 0)
        self.assertFalse(d["models"]["alternate/2"]["central"])
        self.assertTrue(d["models"]["alternate/2"]["prior"])
        with self.assertRaises(ValueError):
            e.reduce([])

        def packets():
            for key in e.stars.GRID:
                yield dict(zip(("law", "shape", "radius"), key)), {
                    "epochs.json": dict(d, key=list(key), steps=e.STEPS, size=32768)
                }

        summary = e.reduce(packets())["models"]["alternate/2"]
        self.assertTrue(summary["prior"]["primary"])
        self.assertFalse(summary["fixed"]["primary"])
