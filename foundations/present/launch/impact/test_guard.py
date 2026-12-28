import unittest
from .guard_study import require_straight, fixture


class ModelTest(unittest.TestCase):
    def test_strict(self):
        for label in ("left","right","abstain"):
            self.assertEqual(require_straight(label,.002),label)
            self.assertEqual(require_straight(label,.0021),"abstain")

    def test_hidden_rotation(self):
        for kind in ("rotation","turn"):
            a=fixture(32,.0002,0.,kind)
            self.assertEqual(a["decision"],"right")
            self.assertEqual(a["guarded"],"right")
