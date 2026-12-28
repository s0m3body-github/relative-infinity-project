"""An internal diagnostic has to pay for itself from a finite reserve."""
import unittest
from . import inspect_cell as c


class Slot(unittest.TestCase):
    def test_ceiling(self):
        for state, expected in zip(c.CHALLENGE,(.5,23/32,61/64,1.)):
            for side in range(2):
                live = c.examiner(state,side)
                self.assertEqual(live["best"], expected)
                self.assertLessEqual(live["paid_donor"],live["wait"])
                self.assertEqual(live["best"], max(live["wait"],live["paid"]))

    def test_face_value(self):
        self.assertEqual(c.examiner((5,3),0)["wait"],5/8)
        self.assertEqual(c.examiner((5,3),0)["paid"],23/32)
        self.assertEqual(c.examiner((5,3),0)["paid_donor"],.5)
        self.assertEqual(c.examiner((5,5),0)["paid"],63/64)

    def test_no_teacher(self):
        result = c.trial(32,711)
        self.assertEqual(result["flags"], [])
        self.assertEqual(len(result["conditions"]), 4)
