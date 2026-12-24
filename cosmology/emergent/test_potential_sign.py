"""Paired positive potentials with identical energy at launch."""
import unittest
from . import potential_sign as q
import numpy as np


class Sign(unittest.TestCase):
    def test_source_off_archive(self):
        source = dict(energy=None,charge=0.,vacuum=0.,kick=0.,rhs=0.,mean=0.,stop=576,growth=0.)
        flags = []
        q.reduce({"AB_48_off_"+str(n):dict(fall=source) for n in (8,16)},flags)
        self.assertEqual(flags,["AB_48_off incomplete"])

    def test_equal_vacuum(self):
        for direction in ("rise","fall"):
            a = q.launch("AB",48,8,direction,0.)
            a.z.fill(0.)
            a.h.fill(0.)
            a.v.fill(0.)
            q.q.step(a,8,8*40)
            self.assertLess(float(max(abs(a.h[1]-q.free(direction,40.)))),2.e-8)

    def test_old(self):
        for kind in ("zero","rolling","coast"):
            state = q.q.launch("AB",48,8,kind,0.)
            q.q.step(state,8,40*8)
            self.assertAlmostEqual(float(np.mean(state.h[1])),q.q.free(kind,40.),delta=2.e-8)

    def test_rest(self):
        a,b = [q.launch("XY",48,8,d,.0001) for d in ("rise","fall")]
        self.assertAlmostEqual(q.q.energy(a,8),q.q.energy(b,8),delta=1.e-10)
        self.assertAlmostEqual(q.initial(b)-q.initial(a),2/384**2,delta=1.e-14)
        self.assertLess(q.initial(a),0.)
        x = q.q.energy(a,8)
        q.q.step(a,8,40)
        self.assertLess(abs(q.q.energy(a,8)/x-1),.0002)
        q.q.step(a,8,-40)
        self.assertLess(max(abs(a.h-b.h).ravel()),1.e-11)
