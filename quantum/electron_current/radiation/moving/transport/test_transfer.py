"""Fix the comparison before calculating the withheld transfers."""
from decimal import Decimal as D, localcontext
import unittest

from . import precision as hp, transfer


class FrameTest(unittest.TestCase):
    def test_derivative_at_fixed_transfer(self):
        with localcontext() as ctx:
            ctx.prec = 52
            m, M, Q = D(".2"), D(".98"), D(".5")
            delta = D("1e-12")
            low, high = (hp.continuum(m, M+s*delta, 32, Q)[-1] for s in (-1, 1))
            _, slope, _, _, _ = transfer.forecast(m, M, Q, 32)
            self.assertLess(abs(slope-(high-low)/(4*M*delta)), D("1e-16"))

    def test_retained_filter_failure(self):
        with localcontext() as ctx:
            ctx.prec = 52
            row = transfer.calculate("original", 32, (256,))
            value = D(row["levels"]["256"]["breit"]["filter"])
            self.assertGreater(abs(value-D("0")), D("1e-6"))
            self.assertLess(abs(value-D("1.871616888893e-6")), D("1e-17"))
