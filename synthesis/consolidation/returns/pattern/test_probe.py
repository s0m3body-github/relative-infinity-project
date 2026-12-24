"""The return law predicts a phase for a probe. Its propagation speed is assumed."""
import unittest
from . import probe as p


class Probe(unittest.TestCase):
    def test_complete_crossing(self):
        for case in ("0","0.4","-0.4"):
            row = p.run("0","0.60",case,"0.4","20")
            empty = p.run("0","0.60",case,"0","20")
            self.assertLess(abs(row["phase_error"]),.003)
            self.assertLess(abs(row["change"]-empty["change"]-.2),.003)
            self.assertLess(abs(row["P_error"]),.0001)
            self.assertLess(abs(row["E_error"]),.0002)
            self.assertLess(abs(row["delay"]),1.e-9)

    def test_direction(self):
        for law in ("third","1"):
            a,b = [p.run(law,"0.60",s,"0","20") for s in ("-0.4","0.4")]
            self.assertLess(a["prediction"],b["prediction"])
            self.assertLess(max(abs(r["phase_error"]) for r in (a,b)),.003)
