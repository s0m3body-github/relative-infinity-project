import unittest
import numpy as np
from . import injections as x


class Injections(unittest.TestCase):
    def test_choice_is_training_only(self):
        templates = np.array([[0.0, 1.0], [2.0, -1.0]])
        observed = np.array([[0.0, 0.9], [1.9, -1.0]])
        i, c = x.best(templates, observed)
        self.assertEqual(list(i), [0, 1])
        np.testing.assert_allclose(c, [0.005, 0.005], atol=1e-14)

    def test_pairing(self):
        with self.assertRaises(ValueError):
            x.combine([])
        rows = x.recover("exp", "exp", 100, dict(exp=4.85), draws=2)
        for obj in rows.values():
            self.assertLess(obj["clean"][0]["held"], 1e-15)
