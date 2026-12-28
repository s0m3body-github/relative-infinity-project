"""Two local clock pairs, a remote inspector and a finite-speed observer."""
import math
import unittest

from simulator.present.train import Train, boost, ramp, ideal, panel, Event


class TrainTests(unittest.TestCase):
    def test_initialization_and_inspection(self):
        universe = Train()
        for t, reading in [(0, 0), (.25, .2), (1, .8), (1.25, 1)]:
            now = universe.inspect_all_physical_states_now(t)
            for value in now["clocks"]["direct"]:
                self.assertAlmostEqual(value, reading)
        self.assertEqual(universe.observe(.25), {})
        self.assertEqual(universe.observe(1.25)["echoes"], (-1, 1))
        self.assertNotIn("comparison", universe.observe(1.25))
        self.assertEqual(universe.observe(2)["comparison"], universe.compare())

    def test_messages(self):
        u = Train()
        for side, expected in [(-1, .2), (1, .8)]:
            self.assertAlmostEqual(u.record(side)["direct"], expected)
            self.assertLess(u.point(side, "hit").time, u.point(side, "write").time)
            self.assertLess(u.point(side, "write").time, u.point(side, "send").time)
            self.assertLess(u.point(side, "send").time, u.point(side, "receive").time)
        self.assertEqual(u.compare(), Train(write=(.6, .3), hold=(3, .2)).compare())
        later = Train(hold=(4, 1))
        self.assertIn("front", later.observe(3))
        self.assertNotIn("comparison", later.observe(3))

    def test_preparations(self):
        for v in [-.95, -.6, 0, .6, .95]:
            u = Train(v, 2)
            result = u.compare()
            for key, expect in dict(A=v, B=-v, direct=v, rigid=math.atanh(v),
                                    reset=0, beat=2*v).items():
                self.assertAlmostEqual(result[key], 2*expect)
            self.assertAlmostEqual(u.slice_difference("rigid", v), 2*(math.atanh(v)-v))
            self.assertAlmostEqual(u.slice_difference("reset", v), -2*v)
            self.assertAlmostEqual(u.slice_difference("A", v), 0)
            self.assertAlmostEqual(u.slice_difference("B", -v), 0)
            self.assertAlmostEqual(u.slice_difference("A", 0), 2*v)

    def test_frame_is_independent_of_preparation(self):
        u = Train()
        self.assertAlmostEqual(u.initial_b_speed, 15/17)
        for w in (-.6, 0, .6):
            times = [boost(u.point(s, "hit"), w).time for s in (-1, 1)]
            self.assertAlmostEqual(times[1]-times[0], w*1.25)
            self.assertEqual(u.chart(w)["payload"], u.compare())
            self.assertAlmostEqual(u.chart(w)["echo"], 1.25 if w else 1)

    def test_motion(self):
        for v in [-.6, 0, .6]:
            for rigid in (True, False):
                left, right = [ramp(v, x, 2, 4, rigid) for x in (-.5, .5)]
                self.assertAlmostEqual(left.start.time, right.start.time)
                self.assertAlmostEqual(right.start.x-left.start.x, 1 if rigid else ideal(v))
                for clock, x in [(left, -.5), (right, .5)]:
                    self.assertAlmostEqual(boost(clock.end, -v).x, x)
                    self.assertAlmostEqual(clock.at(1).time, clock.end.time)
                    self.assertAlmostEqual(clock.at(1).x, clock.end.x)
                if not rigid:
                    for part in (0, .5, 1):
                        self.assertAlmostEqual(left.at(part).time, right.at(part).time)

    def test_reset_and_offsets(self):
        u = Train()
        self.assertAlmostEqual(u.record(-1)["reset"], u.record(1)["reset"])
        self.assertNotEqual(u.record(-1)["A"], u.record(1)["A"])
        self.assertEqual(panel({"A": 1, "B": 6}, {"A": 3, "B": 7})["beat"], 1)
        self.assertEqual(panel({"A": 7, "B": 9}, {"A": 9, "B": 10})["beat"], 1)

    def test_domains(self):
        for v in (1, -1.02, math.nan):
            self.assertRaises(ValueError, Train, v)
        self.assertRaises(ValueError, Train, length=0)
        self.assertRaises(ValueError, Train, write=(0, 1))
        self.assertRaises(ValueError, ramp, .9, -.5, 2, .1, True)
        self.assertRaises(ValueError, Train().inspect_all_physical_states_now, -1)
        self.assertEqual(boost(Event(1, 2), 0), Event(1, 2))
