from fractions import Fraction as F
import unittest
from . import hermes as h


class Hermes(unittest.TestCase):
    def test_slide_units(self):
        for key,(annual,sd) in h.ANNUAL.items():
            value,err = h.CLOCKS[key]
            # Last-digit rounding on both prints, including four annual decimals on slide 17.
            rounding = F("0.0005") + h.CONVERT * (F("0.000005") if key=="eclipses" else F("0.00005"))
            mismatch = abs(annual*h.CONVERT-value)
            # The annual eclipse headline and graph do not agree by last-digit
            # rounding alone. Preserve the observed mismatch and score both.
            if key=="eclipses":
                self.assertEqual(mismatch,F(2677,3944700))
                self.assertGreater(mismatch,rounding)
            self.assertLess(mismatch,err/10)
            self.assertLess(abs(sd*h.CONVERT-err),rounding)

    def test_primary_alternatives_and_early_clock(self):
        self.assertEqual(h.BOXES["spectra"][0][0], F("0.261"))
        self.assertEqual(h.BOXES["light"][0][0], F("0.252"))
        self.assertEqual(h.BOXES["light"][1:],h.BOXES["spectra"][1:])
        self.assertEqual(len(h.r.EARLY),4)
        self.assertEqual(h.band("eclipses",2),(F("9.044"),F("9.136")))
        self.assertEqual(h.band("harmonic",2),(F("8.982"),F("9.262")))

    def test_point_enclosure(self):
        for name in h.BOXES:
            state = [float(t[0]) for t in h.BOXES[name][:5]]
            row = h.a.quantities(state)
            vals,_ = h.a.exact(state)
            for k in ("G","power","feedback"):
                self.assertAlmostEqual(row[k],float(vals[k].high),places=10)
            G,_,fac,alpha=h.c.orbit(*[h.I(F(q)) for q in state[:2]])
            self.assertAlmostEqual(float(G.high),row["G"],places=10)

    def test_all_frequency_domains(self):
        for key in h.BOXES:
            ranges = h.box(key,2)
            for j in (0,1):
                angle=h.frequency(ranges[j],ranges[j+2])
                lo,hi=h.DOMAINS[j]
                self.assertTrue(lo <= angle.a <= angle.b <= hi)
