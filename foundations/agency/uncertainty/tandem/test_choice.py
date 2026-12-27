from unittest import TestCase
from . import choice


class Teaching(TestCase):
    def test_bad_first(self):
        for s in (0,1):
            self.assertEqual(choice.policy(1,s)["score"],.75)
            self.assertGreater(choice.policy(24,s)["score"],.75)

    def test_unlearnable(self):
        for s in (.3,.5,.7):
            self.assertEqual(choice.policy(8,s)["score"],.75)

    def test_no_contact(self):
        r = choice.check(20,0)
        self.assertLessEqual(r["miss"],.75+1e-10)
        self.assertLessEqual(r["tape"],.75+1e-10)
        self.assertFalse(r["flags"])
