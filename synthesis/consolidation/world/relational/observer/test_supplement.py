import math
import unittest
import numpy as np
from . import supplement as s


class Early(unittest.TestCase):
    def test_exact_tie(self):
        for t in (0.,1.,5.,12.):
            self.assertAlmostEqual(s.velocity(1,1,t),s.deadline.critical(s.deadline.speed(1),t)[1])

    def test_both_exits(self):
        self.assertAlmostEqual(s.velocity(1,.999,40),0.)
        self.assertAlmostEqual(s.velocity(1,1.001,40),math.sqrt(2/3))

    def test_middle_block(self):
        a = np.array([[0.],[.3],[.4],[.49],[.6]])
        b = s.bounds(a)
        self.assertEqual((b["lower"],b["upper"]),(3,3))

    def test_noninterval_control(self):
        a = np.array([[0.],[.6],[.1]])
        b = s.bounds(a)
        self.assertEqual((b["lower"],b["upper"]),(1,3))

    def test_fixed_and_worst(self):
        self.assertEqual([s.worst(n)["words"] for n in (50,52)],[2,3])
