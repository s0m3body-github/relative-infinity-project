"""A change in a later susceptibility requires three timed interventions."""
import unittest
from . import cycle as c


class Boundary(unittest.TestCase):
    def test_silent_controls(self):
        for r, l in ((0, 0), (63, 0), (63, 63), (37, 17)):
            for mode in c.MODES:
                self.assertEqual(c.simulate(r, l, 6, mode)[:7], c.old.run(r, l, 1))

    def test_return_is_not_contact(self):
        one = c.compare(63, 0, 1)
        self.assertEqual(one["snapshot"], "1111")
        self.assertEqual(one["error"], "1122")
        self.assertEqual(one["fixed"], "1234")
        joint = c.compare(63, 63, 6)
        self.assertEqual(joint["snapshot"], "1234")
        self.assertEqual(joint["transcript"], "1111")
        self.assertEqual(joint["incoming"], "1234")
        self.assertEqual(joint["error"], "1111")

    def test_all_treatments(self):
        for m in c.MODES:
            for h in range(1, 7):
                self.assertEqual(c.observed(29, 46, h, m), c.scalar(29, 46, h, m))
