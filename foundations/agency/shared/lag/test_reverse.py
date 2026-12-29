from itertools import product
from unittest import TestCase

from .ports import aligned
from .reverse import (initial,choose,advance,estimates,swap,join,terminal,action,
                      verify,terminal_table)


class Reversal(TestCase):
    def test_preload(self):
        for d in (2,3):
            for a,b in product(range(1<<d),repeat=2):
                h = initial(a,b,d)
                self.assertEqual(len([s for s in h if s[1]==d]),16)
                self.assertIsNone(terminal(h))

    def test_observer(self):
        state = initial(0,0,2)
        while terminal(state) is None:
            action_bit = choose(state)
            child = advance(state,action_bit)
            for s in child.values():
                self.assertLess(len(s),len(state))
            state = child[min(child)]
        self.assertIn(terminal(state),range(4))

    def test_direction(self):
        for gate in aligned():
            self.assertEqual(swap(swap(gate)),gate)
            right = estimates(gate)
            left = estimates(swap(gate))
            self.assertEqual(join(left,right),gate)
            for x in range(4):
                self.assertEqual(gate[x]^action(left,right,x),x)

    def test_worst_case(self):
        for a in range(4):
            self.assertLessEqual(verify(2,a)["max"],terminal_table(2))
