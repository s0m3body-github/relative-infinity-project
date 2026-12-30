from fractions import Fraction as F
import unittest
from . import back, cap


class CapTests(unittest.TestCase):
    def test_ordinary(self):
        for k in range(1, 5):
            for n in range(1, 11):
                tv = cap.word_distance(k, n)
                self.assertEqual(tv == 0, n <= k + 1)
                self.assertLessEqual(tv, cap.passive(k, n))

    def test_reader(self):
        for k in (1, 2, 5, 10):
            for seq in ((0, 0), (1, 1), (F(1, 4), 1)):
                for gap in (0, 2):
                    exact = cap.tree(k, 3, seq, gap)
                    row = cap.run(k, 3, seq, [gap], 80)
                    for key, value in exact.items():
                        self.assertLessEqual(abs(row[key]-value), F(1, 10**16))
                    if not any(seq):
                        self.assertEqual(row["changed"], 0)

    def test_backward_slice(self):
        for k in (1, 4, 12):
            seq = (F(1, 4), 1, 0)
            row = cap.run(k, 9, seq, [0], 96)
            record = {key: round(v*cap.UNIT) for key, v in row.items()}
            self.assertEqual(back.check(k, seq, record), 3)
            with self.assertRaises(ArithmeticError):
                back.check(k, seq, dict(record, changed=record["changed"]+4))

    def test_saturated(self):
        # A long run of opposite deliveries resets even the most adverse count.
        for k in range(1, 6):
            out = cap.run(k, 1, (1,)*(2*k), [0], 80)
            self.assertLessEqual(abs(out["agree0"]-cap.q(-k)), F(1, 10**16))

    def test_schedules(self):
        for name in cap.MODES:
            for seq in cap.schedules(name):
                self.assertEqual(len(seq), 864)
                self.assertEqual(sum(seq), 0 if name == "off" else 216)

    def test_blind_wire(self):
        for k in (1, 4):
            no = cap.tree(k, 1, (0, 0, 0), 0)
            for seq in ((1, 1, 1), (F(1, 4), 0, 1)):
                private = cap.tree(k, 1, seq, 0, private=True)
                self.assertEqual(no["agree0"], private["agree0"])
                self.assertEqual(no["steps"], private["steps"])
