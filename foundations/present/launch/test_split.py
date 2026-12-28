"""Momentum flow can carry a different sign outside a finite body."""
import unittest
from .split import opposition


class Flow(unittest.TestCase):
    def test_requirements(self):
        z = dict(matter=.001, velocity=-.002, error=.0002, core=[-.002, -.001, -.003])
        self.assertTrue(opposition(z))
        for change in (dict(core=[-.002, .003, -.003]), dict(error=.0011),
                       dict(velocity=0.), dict(matter=-.001), dict(velocity=None)):
            self.assertFalse(opposition({**z, **change}))
