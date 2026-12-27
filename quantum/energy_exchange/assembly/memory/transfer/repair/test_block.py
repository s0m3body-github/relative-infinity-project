"""Preserve G itself and the reference. A two-flip syndrome must still fool the device."""
from unittest import TestCase
from . import block as b


class Block(TestCase):
    def test_coherent(self):
        import json
        for angle in (0., .03):
            c = b.coherent(angle)
            self.assertLess(c["error"], 1e-10)
            self.assertAlmostEqual(c["retained"], 1.)
            json.dumps(c, allow_nan=False)

    def test_size(self):
        for n in (1, 3, 5):
            self.assertEqual(b.enumerate_spaces(n)["valid"], 0)
        self.assertGreater(b.enumerate_spaces(7)["valid"], 0)

    def test_action(self):
        r = b.action("aligned")
        self.assertAlmostEqual(r["overlap"], 1.)
        self.assertAlmostEqual(r["kept"], 1.)
        self.assertLess(b.action("positive")["overlap"], .01)
        self.assertLess(b.action("three")["kept"], .99)

    def test_read(self):
        for mask in (0, 1, 2, 4, 8, 16, 32, 64):
            r = b.transmit(0, mask)
            self.assertAlmostEqual(r["bell"], 1.)
            self.assertAlmostEqual(r["undo"], 0.)
        self.assertAlmostEqual(b.transmit(0, 3)["bell"], 0.)

    def test_other_errors(self):
        for x, z in ((1, 0), (1, 1), (64, 64)):
            self.assertAlmostEqual(b.transmit(x, z, full=True)["bell"], 1.)
            self.assertAlmostEqual(b.transmit(x, z)["bell"], 0.)

    def test_wrong_column(self):
        self.assertAlmostEqual(b.transmit(0, 1, offset=3)["bell"], 0.)
