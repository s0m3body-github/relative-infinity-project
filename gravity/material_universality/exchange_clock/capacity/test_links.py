import unittest

import numpy as np
from . import links as m


class Local(unittest.TestCase):
    def test_flux_rotation(self):
        # Independent propagation with normalized real two-channel scattering.
        u, v = m.mesh(32, "free", [13])
        z = m.MODES[1]
        r = (m.ramp(v[0, :-1], .125) + m.ramp(v[0, 1:], .125))/2
        l = np.diff(m.ramp(u[0], .125))*2/(z*np.diff(u[0]))
        r = r*np.sqrt(np.diff(v[0]))
        l = -l*np.sqrt(np.diff(u[0]))
        for i, du in enumerate(np.diff(u[0])):
            for j, dv in enumerate(np.diff(v[0])):
                t = z*np.sqrt(du*dv)/4
                c, s = (1-t*t)/(1+t*t), 2*t/(1+t*t)
                r[j], l[i] = c*r[j]+s*l[i], c*l[i]-s*r[j]
        a, flux, _ = m.solve(u, v, .125, retain=True)
        f = a[0, :, :, 0, 1, 2]
        np.testing.assert_allclose((f[-1, 1:]+f[-1, :-1])*np.sqrt(np.diff(v[0]))/2,
                                   r, atol=1.e-12)
        np.testing.assert_allclose(np.diff(f[:, -1])*2/(z*np.sqrt(np.diff(u[0]))),
                                   l, atol=1.e-12)
        self.assertLess(abs(flux[:, 0]).max(), 1.e-11)

    def test_boost_and_rounding(self):
        u, v = m.mesh(32, "wide", [89, 134])
        f, _, _ = m.solve(u, v, 5/16)
        for y in (-2., .75, 4.):
            a, _, _ = m.solve(u, v, 5/16, y)
            np.testing.assert_allclose(a, f, atol=2.e-12)
        np.testing.assert_allclose(f[:, :, 0, :, 0]-f[:, :, 0, :, 1], f[:, :, 0, :, 2], atol=1.e-12)
        self.assertGreater(abs(f[:, :, 1, :, 0]-f[:, :, 1, :, 1]-f[:, :, 1, :, 2]).max(), 0.)
        with self.assertRaises(ValueError):
            m.reduce([])

    def test_cone_and_reflection(self):
        u, v = m.mesh(32, "matched", [93])
        f, _, _ = m.solve(u, v, .5, retain=True)
        np.testing.assert_array_equal(f[0, :, :17, :, :, 0], 0.)
        np.testing.assert_array_equal(f[0, :17, :, :, :, 1], 0.)
        np.testing.assert_allclose(f[0, -1, -1, :, :, 2], 0., atol=1.e-13)
        ref = m.reference(.5)
        for n in (32, 64):
            p, q = m.mesh(n, "free", [None])
            a, _, _ = m.solve(p, q, .5)
            err = abs(a[0, :, 0, :, :2]-ref).max()
            if n == 64:
                self.assertLess(err, .32*previous)
            previous = err
