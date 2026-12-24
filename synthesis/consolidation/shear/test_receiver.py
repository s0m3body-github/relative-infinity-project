import unittest
from . import receiver as r


class Receiver(unittest.TestCase):
    def test_signed_and_inverse(self):
        earth = r.earth()
        self.assertLess(earth["s"][0],1)
        self.assertGreater(earth["s"][1],1)
        self.assertGreater(earth["s"][0],.9976)
        self.assertLess(earth["s"][1],1.0024)
        self.assertLess(earth["records"]["gpb-frame-dragging"]["hajduch"],0)
        self.assertGreater(earth["records"]["lares-combined-nodes"]["hajduch"],0)
        for s in (.50,1.35):
            self.assertTrue(all(not v["inside"] for v in r.score(earth,s).values()))

    def test_three_windows_preserved(self):
        old = r.coarse(r.earth())["tensor"]
        self.assertEqual(old["every"], [[.49,.535],[.945,1.075],[1.32,1.375]])
        self.assertEqual(old["linked"], [[1.,1.]])
        self.assertTrue(r.trial(r.a.load(),1.)["arms"]["every"])

    def test_adverse_effect(self):
        evidence = r.earth()
        self.assertTrue(all(v["inside"] for v in r.score(evidence,1.).values()))
        self.assertFalse(r.score(evidence,1.004)["lares-combined-nodes"]["inside"])
        self.assertFalse(r.score(evidence,.996)["lares-combined-nodes"]["inside"])
