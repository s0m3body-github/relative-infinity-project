"""The preparation, local current and optical detector have separate controls."""
import unittest
import numpy as np


class Tube(unittest.TestCase):
    def test_curvature_and_thermal_number(self):
        from . import evolve as e
        x, trap, short, long = e.mesh(12, 8, .15, (30., 30.))
        i = len(x)//2
        self.assertAlmostEqual(trap[i+12], (np.pi*.15/2)**2)
        self.assertAlmostEqual(short[i]+long[i], -60.)
        self.assertAlmostEqual(short[i+6]+long[i+6], -30.)
        energies, modes, weights = e.initial(trap+short+long, 12, 24)
        np.testing.assert_allclose(weights.sum(1), [10., 20.], atol=1e-10)
        self.assertTrue(np.all(np.diff(weights, axis=1) <= 1e-12))
        self.assertTrue(np.all(weights <= 1.))
        np.testing.assert_allclose(modes.T@modes, np.eye(24), atol=1e-10)

    def test_frozen_real_mode(self):
        from . import evolve as e
        x, trap, short, long = e.mesh(12, 8, .15, (30., 30.))
        E, U, w = e.initial(trap+short+long, 12, 6)
        for offset in (0., 10.):
            image, action, error = e.local(x, trap+short, 30., E[:6], U, 12, .3,
                                           .35, offset, direction=0)
            np.testing.assert_allclose(image[-1], image[0], atol=1.e-10)
            np.testing.assert_allclose(action[-1], U**2, atol=1.e-10)
            self.assertLess(error, 1.e-10)

    def test_mirror_and_time_refinement(self):
        from . import evolve as e
        x, t, s, l = e.mesh(10, 6, .15, (30., 30.))
        E, U, w = e.initial(t+s+l, 10, 4)
        args = (x, t+s, 30., E[:4], U, 10, .45)
        for solver, controls in ((e.wave, (640,)), (e.local, (.22, 0.))):
            a = solver(*args, *controls, direction=1)[0]
            # A four-mode cutoff can split a left/right pair of nearly
            # degenerate trap states. Mirror the input as well as the drive.
            reflected = (x, t+s, 30., E[:4], U[::-1].copy(), 10, .45)
            b = solver(*reflected, *controls, direction=-1)[0]
            np.testing.assert_allclose(a[0], b[0][::-1], atol=1.e-12)
            np.testing.assert_allclose(a[-1], b[-1][::-1], atol=1.e-8)
            np.testing.assert_allclose(a[-1].sum(1), b[-1][::-1].sum(1), atol=1.e-8)
        wave = e.wave(*args, 2048)[0][-1]
        errors = [np.linalg.norm(e.local(*args, step, 0.)[0][-1]-wave)
                  for step in (.32, .04)]
        self.assertLess(errors[1], .1*errors[0])

    def test_image_readout(self):
        from . import camera as c
        x = np.arange(-32., 32., .025)
        clouds = np.array([np.exp(-.5*((x-z)/6.)**2) for z in (0., 1., 2.)])
        for shift in (-.35, 0., .35):
            reading = c.observe(x, clouds, 3., shift)
            self.assertAlmostEqual(reading["camera"], 1., delta=.001)
            self.assertAlmostEqual(reading["moment"], 1., delta=.001)
            self.assertTrue(3.2 < reading["width_px"] < 4.2)
        clouds[-1] += .2*np.exp(-.5*((x+11)/3.)**2)
        image = c.observe(x, clouds, 3., 0.)
        self.assertGreater(abs(image["camera"]-image["moment"]), .05)
