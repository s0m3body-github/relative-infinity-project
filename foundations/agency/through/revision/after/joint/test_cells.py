import unittest
from . import cells as c


class Cells(unittest.TestCase):
    def test_controls(self):
        for mode in c.MODES:
            row=c.compare(.8,mode)
            for tag in ("direct","mix","return","overwrite","write","cooperate"):
                self.assertLess(row[tag],1e-10)
            self.assertGreater(row["reset"],1e-6)
            self.assertAlmostEqual(row["flip"],2*row["reset"])

    def test_edges(self):
        for eta in (.708,.83,.91):
            for mode in c.MODES:
                row=c.compare(eta,mode)
                self.assertGreaterEqual(row["slack"],-1e-10)
                self.assertLess(row["mix"],1e-10)
