import json
import unittest
from fractions import Fraction as Q

from foundations.local_dynamics.motion_phase.diamond.finite import intervals
from foundations.local_dynamics.motion_phase.diamond.fixture import HERE, records
from foundations.local_dynamics.motion_phase.diamond.order import certificate


class FiniteSpin(unittest.TestCase):
    def test_exact_resonant_rotation(self):
        # A drive of 1 MHz alone gives loss sin²(2 pi t), t in microseconds.
        bands = intervals(1, 0, 0, 0, step=Q(1, 8), steps=4)
        for (lo, hi), value in zip(bands, [Q(1, 2), 1, Q(1, 2), 0]):
            self.assertLessEqual(lo, value)
            self.assertLessEqual(value, hi)
            self.assertLessEqual(hi - lo, Q(1, 10**8))

    def test_axial_field_cannot_drive_initial_state(self):
        bands = intervals(0, "1.23", "2.15", ".04", steps=4, width=Q(1, 10**13))
        for lo, hi in bands:
            self.assertLessEqual(lo, 0)
            self.assertGreaterEqual(hi, 0)
            self.assertLessEqual(hi - lo, Q(1, 10**13))

    def test_linear_order_and_degenerate_field(self):
        params = json.loads((HERE / "fixture.json").read_text())["reduced_parameters"]
        self.assertEqual(certificate(params, (-1, 0, 1)), 80)
        for n in (-1, 0, 1):
            self.assertNotEqual(certificate(params, (n,)), 0)
        params[3] = "0"
        self.assertEqual(certificate(params, (-1, 0, 1)), 0)

    def test_replication_uses_frozen_predictions(self):
        a, pa = records("published")
        b, pb = records("additional")
        self.assertEqual(len(a), 25)
        self.assertEqual([x[0] for x in a], list(range(416, 801, 16)))
        self.assertNotEqual(a, b)
        for (pred, chi), (other, second_chi) in zip(pa, pb):
            self.assertEqual(pred, other)
            self.assertGreater(chi, 37.652484)
            self.assertLess(second_chi, 37.652484)
