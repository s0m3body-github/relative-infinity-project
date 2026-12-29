from itertools import product
from unittest import TestCase
from .tag import TYPES, answers, limits, paired, refreshed


class Calibration(TestCase):
    def test_six_laws(self):
        programs = [answers(f,g) for f,g in product(range(4), repeat=2)]
        self.assertEqual(len(set(programs)), 6)
        self.assertEqual(set(programs), set(TYPES))
        for z in programs:
            t = int(z[0] != z[2])
            self.assertEqual(limits(z,1), (t,t))
            for j in (0,1):
                self.assertEqual(paired(z,z,j), t)

    def test_direct_command_fails(self):
        with self.assertRaises(ValueError):
            limits((1,1,-1,-1),1)
        with self.assertRaises(ValueError):
            limits((2,-2,-2,-2),2)

    def test_repeat_or_renew(self):
        flat, xor = [TYPES[:2], TYPES[4:]]
        self.assertEqual(refreshed(flat), refreshed(xor))
        self.assertEqual(limits((0,0,0,0),2), (0,2))
        self.assertEqual(paired(flat[0],flat[0],0), 0)
        self.assertEqual(paired(xor[0],xor[0],0), 1)
        self.assertEqual(limits((10,2,4,8),12), (3,5))
