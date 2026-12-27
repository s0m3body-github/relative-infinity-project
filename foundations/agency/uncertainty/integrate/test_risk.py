"""Check both sides of the old three-setting decision at the midpoint."""
from math import exp
from unittest import TestCase
from . import carrier


class Risk(TestCase):
    def test_midpoint(self):
        row = carrier.exact(43,carrier.F(1))
        n = row["trial"]["old"]
        # Three equal samples of length n/3. Each score is in [-1,1].
        self.assertLessEqual(exp(-n*(row["S"]-1)**2/72),.01)
        self.assertGreater(exp(-(n-3)*(row["S"]-1)**2/72),.01)
