from unittest import TestCase
from math import sqrt
import numpy as np
from . import writer_code as bank


class Acquisition(TestCase):
    def test_receipt_only(self):
        for i in range(15):
            speeds = [v if j<i else 0. for j,v in enumerate(bank.speeds())]
            self.assertEqual(bank.decode(speeds),i)
        with self.assertRaises(ValueError):
            bank.decode([0.]+bank.speeds()[1:])

    def test_contacts(self):
        state,_ = bank.prepare(0)
        control,_ = bank.prepare(15)
        self.assertEqual(len(state[0]),29)
        self.assertEqual(len(state[-1]),28)
        self.assertEqual(len(control[-1]),14)
        for k in (0,1,2):
            np.testing.assert_array_equal(state[k],control[k])
        for i in range(15):
            w = bank.gain(i)
            self.assertAlmostEqual(bank.prepare(i)[0][3][0,0].real,sqrt(float(w)))
