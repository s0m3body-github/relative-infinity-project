"""Instrument checks for exchanged cycles and accumulated readings."""
import unittest
import numpy as np
from . import signal_comparison as s


class Signals(unittest.TestCase):
    def test_unarchived_orientation(self):
        key = "384_equal_0.375_left_96"
        self.assertIsNone(s.previous_meeting({},key))
        with self.assertRaises(KeyError):
            s.previous_meeting({},key.replace("equal","inferred"))
        self.assertEqual(s.previous_meeting({"path_"+key:{"time":513.}},key),513.)

    def test_constant_rates(self):
        t = np.arange(-32.,256.,.125)
        z = np.stack((.375*t,-.375*t))
        v = np.stack((.12*t,.08*t))
        data = s.compare(t,z,v,128.)
        self.assertAlmostEqual(data["arrival"],128/.75,places=10)
        for packet in data["gates"].values():
            self.assertAlmostEqual(packet["before"]["ratio"],2/3,places=10)
            self.assertAlmostEqual(packet["after"]["ratio"],2/3,places=10)
            self.assertAlmostEqual(packet["cycles"],0.,places=10)
        self.assertAlmostEqual(data["exchange"]["1"]["AB"],(2/3)*2.2,places=10)

    def test_accumulation_survives_equal_end_rates(self):
        t = np.arange(-32.,256.,.125)
        z = np.stack((.375*t,-.375*t))
        v = np.stack((.12*t+.01*np.clip(t-1.,0.,10.),.08*t))
        data = s.compare(t,z,v,128.)["gates"]["1"]
        self.assertAlmostEqual(data["cycles"],.1,places=10)
        self.assertAlmostEqual(data["drift"],0.,places=10)
