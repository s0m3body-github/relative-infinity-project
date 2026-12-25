"""Distinguish a local mode pair from two channels and signs from counts."""
import unittest
from math import sqrt
from simulator.observation import ReaderMemory
from . import geometry


class Reader(unittest.TestCase):
    def test_only_second_pair(self):
        for first in ((0.,0.),(1j,3.)):
            record = geometry.s_only(ReaderMemory(first,(.5,sqrt(.75))))
            self.assertAlmostEqual(record,.5)
        with self.assertRaises(TypeError):
            geometry.s_only([1.,0.])

    def test_blind_zero(self):
        self.assertEqual(geometry.candidates(0.),[0])
        self.assertEqual(geometry.candidates(0.,0.),[])
        self.assertEqual(geometry.candidates(0.,sqrt(.75)),[0])

    def test_hardware(self):
        state,_,readers = geometry.setup(4,3,"s")
        first,second = readers
        links = [tuple(row) for row in state[-1]]
        self.assertIn((2,first[0],0),links)
        self.assertNotIn((1,first[0],0),links)
        self.assertNotIn((3,*first),links)
        self.assertIn((3,*second),links)
        self.assertIn((1,second[0],0),links)

    def test_quiet_cut_begins_at_first_reader(self):
        state,_,readers = geometry.setup(7,3,"fraction")
        _,incoming = geometry.trial(7,3,"fraction",128)
        self.assertEqual(len(incoming),len(state[0])-readers[0][0])
        self.assertAlmostEqual(incoming[0,0].real,-6.)
