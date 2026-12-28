import unittest
from .age_study import evaluate, read_age, pair


class AgeTest(unittest.TestCase):
    def test_exact_tie(self):
        templates = {0:[[1,0]],1:[[1,3]]}
        self.assertEqual(read_age(templates,[1,3],1),[None,0])
        self.assertEqual(read_age(templates,[1,3],2),[1,-3])
        self.assertEqual(read_age(templates,[1,1],2),[0,1])

    def test_history(self):
        a,b = [evaluate(f"8_1_{l}_full") for l in (112,126)]
        self.assertEqual(a["patch"],0)
        self.assertTrue(6<a["state"][1]["advance"]<6.5)
        self.assertGreater(pair(a,b),1e-4)
        self.assertGreater(pair(a,a),1e-4)
        self.assertEqual(a["state"][0]["origin"],a["state"][1]["origin"])
        reset = evaluate("8_1_112_reset")
        self.assertEqual(pair(reset,reset),0)
