from unittest import TestCase
from . import writer_check as check


class Audit(TestCase):
    def test_incompatible_demands(self):
        self.assertEqual(len(check.witnesses(["000","110"])),3)
        self.assertEqual(len(check.witnesses(["100","000"])),2)
        self.assertEqual(len(check.witnesses(["0101","1010"])),2)

    def test_no_predictor_data(self):
        state = check.prepare(0,1.01)
        self.assertEqual(len(state[0]),6)
        self.assertEqual(state[-1].shape,(5,4))
        self.assertAlmostEqual(state[3][0,0],1.)

    def test_first_signal(self):
        for n in (0,9):
            row = check.trial(n,1.)
            self.assertEqual(row["decision"],int(n==0))
            self.assertFalse(row["flags"])
