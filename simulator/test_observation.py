"""Access tests on the physical register. No simulator state in a decoded record."""
from dataclasses import FrozenInstanceError, fields
from math import sqrt
import unittest

from .observation import Body, World, Record, obj, project, obs, infer


def crossing(phase, written=True):
    # The outgoing carrier differs even though its generator is unchanged.
    z = (phase,0,0,0) if written else (phase/sqrt(2),phase/sqrt(2),0,0)
    return World((Body(0,0,10,(1,0,0,0)),Body(-2,1,1,z),
                  Body(-6,2,2,(1/sqrt(2),)*4)),
                 ((0,1,0),(1,2,0),(2,2,0)))


class Access(unittest.TestCase):
    def test_equal_observer_and_future_inputs(self):
        a,b = (obj(crossing(sign),512,1/128) for sign in (-1,1))
        self.assertNotEqual(a.bodies[1],b.bodies[1])
        self.assertGreater(a.bodies[1].x,1)
        self.assertEqual(a.bodies[0],b.bodies[0])
        self.assertEqual(a.bodies[2],b.bodies[2])
        for _ in range(4):
            a,b = (obj(w,128,1/128) for w in (a,b))
            self.assertEqual(a.bodies[0],b.bodies[0])
            self.assertEqual(a.bodies[2],b.bodies[2])
        self.assertEqual(infer(obs(project(a,2))),(1,))

    def test_equal_display_is_not_equal_state(self):
        a,b = (obj(crossing(1,active),512,1/128) for active in (True,False))
        self.assertEqual(obs(project(a,2)),obs(project(b,2)))
        self.assertNotEqual(a.bodies[0],b.bodies[0])
        self.assertEqual([infer(obs(project(obj(w,512,1/128),2))) for w in (a,b)],[(1,),(0,)])

    def test_no_context_or_write_through(self):
        original = crossing(1)
        after = obj(original,1024,1/128)
        reader = project(after,2)
        record = obs(reader)
        self.assertEqual([f.name for f in fields(record)],["first","second"])
        self.assertEqual(infer(obs(reader,second=False)),(1,8))
        with self.assertRaises(FrozenInstanceError):
            record.first = 100
        for function in (obs,infer):
            with self.assertRaises(TypeError):
                function(after)
        self.assertEqual(original,crossing(1))
        self.assertEqual(obj(original,1024,1/128),after)

    def test_no_forced_choice(self):
        self.assertEqual(infer(Record(0.,0.)),())
        self.assertEqual(infer(Record(0.,None),error=1.),tuple(range(9)))
        with self.assertRaises(ValueError):
            infer(Record(0.,0.),error=-1.)

    def test_reject_invalid_preparation(self):
        with self.assertRaises(ValueError):
            World(crossing(1).bodies,((1,-1,0),))
        with self.assertRaises(ValueError):
            Body(0,0,1,(0,0))
        with self.assertRaises(ValueError):
            obj(crossing(1),-1,.5)
