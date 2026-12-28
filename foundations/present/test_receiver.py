"""What the local packet can distinguish on the way back."""
import unittest
from simulator.present.receiver import Packet, challenge


class Receivers(unittest.TestCase):
    def test_return_needs_memory(self):
        for outside in (0j, .1j):
            packet = Packet(1)
            packet.sample(outside, .1)
            self.assertEqual(packet.direction, -1)
            packet.sample(outside, .1)
            self.assertIsNone(packet.phase)
            packet.sample(1., .1)
            packet.sample(outside, .1)
            self.assertIsNotNone(packet.phase)
            self.assertEqual(packet.direction, 0)
            self.assertRaises(ValueError, packet.sample, 1, .1)

    def test_negative_velocity(self):
        r = challenge(16, -.6, 1., .4)
        self.assertEqual(r["old"]["side"], "right")
        self.assertEqual(r["new"]["side"], "left")
        self.assertGreater(r["new"]["arrival"], 10)

    def test_positive_velocity(self):
        r = challenge(16, .6, 1., .4)
        self.assertEqual(r["old"], r["new"])
        self.assertEqual(r["new"]["side"], "left")
