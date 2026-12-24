"""Frozen nominal transfer and a case the classical local control must miss."""
import unittest


class Transfer(unittest.TestCase):
    def test_published_claims(self):
        from .transfer import run
        row = run("2","0")
        self.assertAlmostEqual(row["delft"]["expected"],240.,delta=1e-6)
        self.assertEqual(row["delft"]["observed"],237)
        self.assertAlmostEqual(row["molecules"]["e"]["rms"],.13170947,delta=1e-6)
        self.assertAlmostEqual(row["molecules"]["f"]["rms"],.25314927,delta=1e-6)
        self.assertAlmostEqual(row["ions"]["plus"]["v"],.98995,delta=.002)
        self.assertGreaterEqual(run("0","0")["ions"]["plus"]["rows"]["9"]["prediction"],1-1e-12)

    def test_unavailable_visibility(self):
        from .transfer import ion_series
        row = ion_series({2:[.60,.02],3:[.46,.01]},True,0,1.)
        self.assertEqual(row["v"],1.)
        self.assertGreater(row["required"],1.)
        self.assertGreater(row["training_residual"],.1)
