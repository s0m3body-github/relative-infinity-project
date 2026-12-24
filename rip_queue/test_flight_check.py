"""One physical class may never switch between different calibration strengths."""

import unittest
from . import flight_check as check


class Check(unittest.TestCase):
    def test_selection(self):
        stride = check.ss.fs.STRIDE
        self.assertEqual(
            check.spreads([(4, 0.5), (6 * stride + 3, 0.5)]), [6 * stride + 3]
        )
        with self.assertRaises(ValueError):
            check.spreads([(stride + 12, 0.8), (4, 0.2)])
