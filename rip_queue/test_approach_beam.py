"""The finite-beam reconstruction must recover the independent monochromatic archive."""

import unittest
import numpy as np
from . import approach_beam as beam
from . import approach_score as score


class Beam(unittest.TestCase):
    def test_exact_centre_reference(self):
        for case in score.record()["examples"]:
            for n in ("34", "36"):
                b = beam.counts(
                    case,
                    n,
                    54.4,
                    beam.t.rp.source(beam.t.donors.INPUT)[f"{n}-54.4"]["run"],
                )
                y = b["counts"][:, 0] / b["counts"][:, 1]
                np.testing.assert_allclose(
                    y, case["beams"][n + "-54.4"]["predictions"], atol=2.0e-9, rtol=0.0
                )
                self.assertGreater(b["margin"], 0)
                self.assertLess(b["integral_change"], 1.0e-9)
