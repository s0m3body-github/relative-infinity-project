"""Blind transfer checks on independent synthetic records."""

import unittest
import numpy as np
from . import instruments as s


class Instruments(unittest.TestCase):
    def test_alignment_and_false_delay(self):
        for v in s.SPEEDS:
            t, records = s.source("chirp", "narrow", "supported", v)
            for shift in (-1 / 32, 1 / 32):
                data = s.receive(t, records, 1024, shift, 0, 0, 0, 0, None)
                lag, naive, corrected = s.infer(*data)
                self.assertLess(abs(lag - shift), 0.001)
                self.assertEqual(s.SPEEDS[np.argmin(corrected)], v)
                self.assertLess(min(corrected), 0.003)
                if v == 1 and shift > 0:
                    self.assertNotEqual(np.argmin(naive), np.argmin(corrected))

    def test_detector_error_is_not_a_common_offset(self):
        t, fields = s.source("double", "broad", "unsupported", 1)
        a = s.infer(*s.receive(t, fields, 1024, 0, 0, 0, 0, 0, None))
        b = s.infer(*s.receive(t, fields, 1024, 0, 0, 1 / 32, 0, 0, None))
        self.assertEqual(a[0], b[0])
        self.assertNotEqual(np.argmin(a[2]), np.argmin(b[2]))

    def test_packet_and_reduction_guards(self):
        args = ("double", "narrow", "supported", "0.9", 256, 0)
        x = s.trials(*args, repeats=2)
        self.assertEqual(x, s.trials(*args, repeats=2))
        self.assertEqual(len(x["conditions"]), len(s.SETTINGS) * len(s.NOISE))
        with self.assertRaises(ValueError):
            s.reduce_trials([])
