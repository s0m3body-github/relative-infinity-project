"""Integration with all prior events and the signed detector."""

import unittest
import numpy as np
from . import bridge_library as b


class Library(unittest.TestCase):
    def test_detector(self):
        case = b.m.Switch("A", "L")
        direct = b.substitute(case)
        row = case.evaluate(63)[0]
        zero = {j: np.zeros_like(x["start"])[None] for j, x in direct.packets.items()}
        y = direct.counts(zero, {j: v[0].real for j, v in zero.items()})
        np.testing.assert_allclose(y, row, atol=1.0e-10, rtol=0.0)
