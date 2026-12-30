import unittest
from . import source as s
from .optics import model,DATA


class Source(unittest.TestCase):
    def test_operator(self):
        for key in DATA:
            for calibrated in (True,False):
                z,x=(.99,.98) if calibrated else (1.,1.)
                state=[1.,0.,0.,0.,z,0.,0.,0.,x]
                nominal=model(key,calibrated)
                raw=s.filters(key,s.ZERO)
                p=s.dot(raw["prob"],state)
                self.assertAlmostEqual(p,nominal["prob"])
                for name in ("S","W"):
                    self.assertAlmostEqual(s.dot(raw[name],state)/p,nominal[name])

    def test_certificate(self):
        # Even with arbitrary unobserved quantities a contradictory pair
        # of half spaces has to be rejected by adding the two inequalities.
        raw={"lo":[.1,1.]+[0.]*7,"hi":[.2,-1.]+[0.]*7}
        self.assertAlmostEqual(s.certificate(raw)["margin"],.15)
        raw["lo"][0]=-.3
        self.assertLessEqual(s.certificate(raw)["margin"],0.)

    def test_all_sources(self):
        row=s.audit(s.ZERO,2.,True)
        self.assertGreater(row["margin"],1e-6)
