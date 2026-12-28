import unittest
from .contact_study import evaluate, record, classify, contrast


class ContactTest(unittest.TestCase):
    def test_ties(self):
        tables = [[0,2],[0,9],[7,0]]
        self.assertIsNone(classify(tables,[0,3],1))
        self.assertEqual(classify(tables,[0,3],5),0)
        self.assertEqual(classify(tables,[1,9],5),1)

    def test_local(self):
        a,b = [evaluate(f"8_1_56_{m}_joined") for m in (0,1)]
        self.assertEqual(len(record(a)),5)
        self.assertGreater(contrast(a,b),1e-5)
        self.assertGreater(a["kick"],0)
        self.assertAlmostEqual(a["kick"],b["kick"],places=12)
        for k in ("main","blind"):
            c,d = [evaluate(f"8_1_56_{m}_{k}") for m in (0,1)]
            self.assertEqual(record(c),record(d))
