"""What movement, a spin mark and an imperfect toggle must do."""
from unittest import TestCase
from . import motion as m


class Motion(TestCase):
    def test_free(self):
        for t in (1., 3., 9.):
            self.assertAlmostEqual(m.free(t), 2*t*t)

    def test_coordinates(self):
        for u in (-2., 0.):
            for fault in (0., .12):
                self.assertLess(m.explicit(7, u, fault), 1e-10)

    def test_odd(self):
        for u in (-2., 0.):
            r = m.trial(96, 10, u, 0., True)
            self.assertFalse(r["flags"])
            self.assertGreater(r["even"]["decoded"], 1e-9)
            self.assertLess(r["odd"]["decoded"], 1e-20)

    def test_idle_toggle(self):
        r = m.trial(96, 10, 0., .1, True)
        self.assertFalse(r["flags"])
        self.assertGreater(r["odd"]["decoded"], 1e-10)
