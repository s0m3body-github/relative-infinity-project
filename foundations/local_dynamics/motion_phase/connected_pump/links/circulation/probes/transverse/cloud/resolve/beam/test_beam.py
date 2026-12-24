"""Decide the observable and the refutations before calculating any new trajectories."""
import unittest
import numpy as np


class Beam(unittest.TestCase):
    def test_only_declared_depth_changes(self):
        from ..paired import config
        for drive in ("5","15"):
            for name,base,offsets in (("depth","finehalf",(-2,-1,1,2)),
                                      ("clock","finequarter",(-3,-1,1,3)),
                                      ("space","finest",(-3,-1,1,3))):
                for i in offsets:
                    q=config(drive,f"{name}{i:+d}")
                    expected=config(drive,base)
                    self.assertAlmostEqual(q["l"],30.+.3*i)
                    self.assertEqual(dict(q,l=30.),expected)
            with self.assertRaises(ValueError):
                config("15","space+0")

    def test_sum_photons_before_fit(self):
        from .analysis import combine
        from ... import study as s
        def cloud(n):
            pixels=np.arange(-12,13)
            frame=np.exp(-.5*((pixels[None,:]-np.array([[0.],[n/2],[n]]))/2.)**2)
            data={k:frame.tolist() for k in ("normal","broad","left","right")}
            data.update(mass=frame.sum(1).tolist(),first=(frame@pixels/s.camera.PIXEL).tolist(),
                        side=[0,0,0],edge=[0,0,0],action=[0,0,0])
            return dict(weight=1.,tail=0.,data=data)
        one,two=cloud(0.),cloud(6.)
        mix=combine([one,two],[.8,.2])
        result=s.display("5",[{"equal":mix}],"equal")
        self.assertAlmostEqual(result["moment"][-1],1.2/s.camera.PIXEL,delta=.03)
        self.assertGreater(abs(result["moment"][-1]-result["image"][-1]),.5)
        for weights in ([.4,.4],[-1.,2.],[1.]):
            with self.assertRaises(ValueError):
                combine([one,two],weights)

    def test_all_spreads_share_the_labelled_mean(self):
        from .analysis import spreads
        for levels in ((-3,-1,0,1,3),(-3,-2,-1,0,1,2,3)):
            for name,weights in spreads(levels).items():
                self.assertAlmostEqual(sum(weights.values()),1.)
                self.assertAlmostEqual(sum(i*w for i,w in weights.items()),0.)
                self.assertFalse(set(weights)-set(levels))
