"""The cross-check is independent of every withheld receiver value."""
import unittest
import numpy as np
from . import validation as v, angular


class Reserved(unittest.TestCase):
    def test_primary(self):
        rows = v.prepare("0","diffusion","fidelity","redistribute","accepted")
        witness = np.array([np.outer([15/48,0,33/48],[31/48,0,17/48]).ravel()])
        y = angular.readout(rows,witness)[0]
        self.assertAlmostEqual(y[30],-.709401963757989,places=9)
        self.assertAlmostEqual(abs(y).max(),1.2847014400814838,places=9)

    def test_no_peeking(self):
        rows = v.prepare("0.5","linear","transverse","kick","measured")
        a = v.search(rows,12)
        for tag,group in rows[15.][1].items():
            if tag!="six":
                for key in group:
                    group[key] = (0.,.0001)
        b = v.search(rows,12)
        self.assertEqual(a["six"]["directions"],b["six"]["directions"])
        self.assertLess(a["six"]["reserved"],b["six"]["reserved"])
        self.assertEqual(b["joint"],0)
        self.assertEqual(a["total"],8281)

    def test_replay(self):
        rows = v.prepare("1","diffusion","axes","turn-both","low")
        out = v.search(rows,6)
        for group in v.GROUPS:
            self.assertEqual(len(out[group]["widths"]),42)
            self.assertLessEqual(out["joint"],out[group]["fits"])
