from fractions import Fraction as F
from unittest import TestCase
from .lags import marked, moments, solve, move, wire, lost, history_law


class DelayedRead(TestCase):
    def test_sign_code(self):
        self.assertEqual([sum(marked(i,c) for c in range(4)) for i in range(6)],
                         [0,0,0,0,4,-4])

    def test_receiver(self):
        p = move((1,2,3,4,5,0), 2)
        start = (0,1,1,0,2,1)
        data = moments(p,start,F(3,5))
        self.assertEqual(wire(p,start,F(3,5)), data)
        self.assertEqual(solve(data)[0],F(3,5))

    def test_pure_delay(self):
        self.assertEqual(solve([F(2,7)*F(1,7)**k for k in range(1,13)]), (F(2,7),1))
        self.assertEqual(solve([F(0)]*12), (0,0))
        data = moments(move((1,2,3,4,5,0),0), (1,0,0,0,0,0),F(1))
        self.assertEqual(solve(data), (0,0))
        with self.assertRaises(ValueError):
            solve(data[:11])

    def test_hidden_refresh(self):
        left,right = [lost(i) for i in (0,1)]
        for p,start in (left,right):
            self.assertEqual(set(map(sum,p)),{2})
            self.assertEqual(wire(p,start,F(1)),moments(p,start,F(1)))
        for menu in [(3,3,2,0),(0,1,2,3)]:
            self.assertEqual(history_law(*left,menu),history_law(*right,menu))
        self.assertNotEqual(left[1],right[1])
        self.assertEqual(moments(*left,F(1)),moments(*right,F(1)))

    def test_bias(self):
        p = move((1,2,3,4,5,0),3,4)
        true = (0,0,0,0,1,0)
        self.assertEqual(solve(wire(p,true,F(1))), (1,6))
