from unittest import TestCase
from . import score as s


class Score(TestCase):
    def test_tail_and_labels(self):
        for size in (3,5):
            for r in (1,2):
                q = s.assess(size,r)
                self.assertEqual(len(q["reserved"]),12)
                self.assertLess(q["old"],.01)
                self.assertGreater(q["ordinary"],.01)
                self.assertLess(q["undone"],1e-10)
                self.assertGreater(q["worst_reset_lower"],0.)
                self.assertFalse(q["flags"])

    def test_disconnected(self):
        self.assertEqual(s.disturbance(0.,[.5,.5],[1.,0.]),0.)
        self.assertAlmostEqual(s.disturbance(.8,[.8,.2],[.2,.8]),.0064)
    def test_coverage(self):
        self.assertEqual(len(s.tables(90)),17)
        self.assertEqual(len(s.tables(120)),17)
        self.assertEqual(s.tables(60)[0],s.targets.previous(60,104))
