from itertools import product
from unittest import TestCase

from .ports import ISOLATED, CROSS, SORT, aligned
from .delay import (step, run, codes, read, fixed, recover, signature,
                    no_command, correction)


class Delay(TestCase):
    def test_timing(self):
        # Preload 0 then 1, send 1 then 0, observe the right copy two rounds later.
        self.assertEqual(step(ISOLATED,0,2,2,1), (2,3))
        self.assertEqual(run(ISOLATED,[0,0,0],2,6)[0], [2,1,1])

    def test_minimum(self):
        self.assertEqual(fixed(1),(0,1,0,2,0))
        for d in range(1,21):
            self.assertEqual(len(fixed(d)),d+4)
            self.assertEqual(len(set(codes(fixed(d),d))),16)
        for word in product(range(3),repeat=4):
            self.assertLess(len(set(codes(word,1))),16)

    def test_no_hidden_reference(self):
        word = fixed(1)
        book = codes(word,1)
        for f in aligned():
            for seed in range(64):
                obs,_ = run(f,word,1,seed)
                seen = read(obs,1)
                self.assertEqual(seen,signature(f,word,1))
                self.assertEqual(recover(book,seen),f)
                self.assertEqual(correction(f,2)^f[2],2)

    def test_feedback_hides_some_differences(self):
        self.assertTrue(no_command(CROSS,4) & no_command(SORT,4))
        self.assertNotEqual(no_command(CROSS,4),no_command(ISOLATED,4))
