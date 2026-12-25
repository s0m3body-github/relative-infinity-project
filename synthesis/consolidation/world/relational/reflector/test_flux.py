"""Check both ways of observing the energy without imposing a return."""
import unittest
from .flux import trial


class Windows(unittest.TestCase):
    def test_right_first(self):
        z = trial(2,128,16.,128)
        first = z["right"][0]
        self.assertAlmostEqual(first["before"],.01,delta=1.e-8)
        self.assertTrue(.989<first["energy"]/.01<.992)
        self.assertLess(z["max_local"],1.e-5)
        self.assertLess(z["balance"],1.e-5)
        self.assertAlmostEqual(first["return"]+first["loss"]+first["stored_lab"],.01,delta=1.e-7)

    def test_locked_controls(self):
        z = trial(4,128,16.,128)
        self.assertEqual(len(z["left"]),8)
        self.assertTrue(all(x["clock"] is not None for x in z["left"]))
        self.assertLess(abs(z["left"][0]["ideal_interval"]-2),1.e-10)
        self.assertLess(abs(z["right"][0]["before"]-.0001),1.e-10)
