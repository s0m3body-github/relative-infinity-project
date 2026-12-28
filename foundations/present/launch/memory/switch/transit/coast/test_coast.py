"""Prediction and adverse controls for the flight to the meter."""
import unittest

import numpy as np

from ....decision import rotate
from ...spectrum import TURN
from ...crossing import E0
from ..internal import Contact
from ..veto.gate import Latch, Meter, deliver, fire, project
from .approach import H, FLIP, Path, return_check, plans, settle
from .passage import contacts, measure


class Timing(unittest.TestCase):
    def test_return(self):
        for v in (.87, 1., 1.18):
            for d in (TURN-H, TURN+H, TURN/2-H):
                z=Path(d, speed=v)
                time,velocity,extent=return_check(z,1024)
                self.assertAlmostEqual(time,d,places=8)
                self.assertAlmostEqual(velocity,v,places=8)
                self.assertAlmostEqual(extent,v*d/np.pi,places=6)
                self.assertAlmostEqual(z.wait,d)
                self.assertAlmostEqual(z.energy,E0*v*v/2)
        with self.assertRaises(ValueError):
            Path(-H)
        with self.assertRaises(ValueError):
            Path(TURN, bias=-1.)

    def test_faults(self):
        p=plans(True)
        for k in ("return","tail","straight"):
            l,r=p[k+"100"]
            self.assertAlmostEqual(l.path.wait,TURN-H)
            self.assertAlmostEqual(r.path.wait,TURN+H)
        self.assertAlmostEqual(p["return99"][0].path.wait,TURN-H)
        self.assertGreater(p["straight99"][0].path.wait,TURN-H)
        self.assertAlmostEqual(p["tail99"][1].path.wait,TURN-H+2*H/.99)
        self.assertAlmostEqual(Path(TURN,bias=.01).wait,TURN/1.01)
        self.assertAlmostEqual(Path(TURN,relative=.01).offset,.01)
        self.assertNotEqual(p["one1"][0].path.wait,TURN-H)
        self.assertEqual(p["one1"][1].path.wait,TURN+H)

    def test_arrivals(self):
        for a,b in ((1.2,2.1),(1.2,0.),(-3.,-4.),(-3.,2.),(.5,.5)):
            for opposite in (True,False):
                self.assertEqual(settle(a,b,1.,2.,opposite),settle(a,b,2.,1.,opposite))
        self.assertEqual(settle(1.2,-2.1,1.,1.,True),1)
        self.assertEqual(settle(.5,.5,1.,1.,False),0)
        pending=deliver(Latch(),1,Meter(5))
        self.assertIsNone(project(fire(pending,False)))
        self.assertEqual(pending.slots[1],Meter(5))

    def test_fold(self):
        x=np.arange(1.,17.)[None,:]
        self.assertLess(np.max(abs(rotate(x,TURN/2)-x*FLIP)),1.e-12)
        matrices=contacts()
        d,e=(Contact(matrices[k]).slope(.34)[0] for k in ("full","fold"))
        u=FLIP[::2]
        self.assertLess(np.max(abs(u[:,None]*d*u[None,:]-e)),1.e-10)
        self.assertGreater(np.max(abs(d-e)),1.e-5)

    def test_full_motion(self):
        x=np.arange(1.,17.)[None,:]*.7
        out=measure(x,{"normal":plans(False)["return100"],
                       "short":plans(False)["fold100"]})
        self.assertEqual(out["flags"],[])
        self.assertLess(np.max(np.abs(np.array(out["readings"]["normal"])[0,:2]-
                                     np.array(out["readings"]["short"])[0,:2])),1.e-7)
        self.assertGreater(out["readings"]["normal"][0][2],TURN)
        self.assertGreater(out["readings"]["normal"][0][2]-out["readings"]["short"][0][2],12.)
