"""Prepare both bands at the actual starting phase, before any advance."""
import unittest

import numpy as np


class Loading(unittest.TestCase):
    def test_first_excited_mode_derivative(self):
        from . import returns
        k = np.array([-.65, 1.77])
        for origin in (-.007, 0., .007):
            def start(ks):
                return returns.prepare("fast", 20, ks, .001, 4, 0., order=1, origin=origin)
            for z, lo, hi in zip(start(k), start(k-1.e-5), start(k+1.e-5)):
                np.testing.assert_allclose(z[:, 1], (hi[:, 0]-lo[:, 0])/2.e-5,
                                           atol=2.e-6, rtol=2.e-6)

    def test_phase_periodicity(self):
        from . import loading, grid
        ks = grid.nodes(4)
        for f in (loading.wave, loading.local):
            a = f(2.5, ks, .007, "wave" if f is loading.wave else "fine")
            b = f(2.5, ks, 1.007, "wave" if f is loading.wave else "fine")
            for u, v in zip(a, b):
                np.testing.assert_allclose(u["position"], v["position"], atol=1e-8)

    def test_incoherent_mixture_before_camera(self):
        from . import loading
        def cloud(signal, shift):
            s = np.full((2, 2), signal)
            return dict(moment=s*shift, signal=s, position=s*0.+shift,
                        initial_signal=s, initial_moment=0*s)
        a, b = cloud(1., 1.), cloud(3., -1.)
        np.testing.assert_allclose(loading.blend(a, b, .1, "fine"), [.5, .5])
        np.testing.assert_allclose(loading.blend(a, b, .1, "wave"), [.8, .8])
