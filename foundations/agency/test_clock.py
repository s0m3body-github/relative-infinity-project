from unittest import TestCase
from . import cursor


class Autonomous(TestCase):
    def test_return(self):
        for early in (True, False):
            z = cursor.run(1, 1, early, True, 0, 1)
            self.assertAlmostEqual(z["F"], 31/32 if early else 1)
            self.assertAlmostEqual(z["answer"], 1.)
            self.assertAlmostEqual(z["endpoint"], 1.)

    def test_missing_link(self):
        self.assertAlmostEqual(cursor.run(2, 1, True, False, 0, 1, broken=True)["endpoint"], 0)

    def test_change_unit(self):
        a,b = (cursor.run(2, s, True, True, 1, 1) for s in (1,4))
        self.assertAlmostEqual(a["F"], b["F"])
        self.assertAlmostEqual(a["frequency"], 4*b["frequency"])
