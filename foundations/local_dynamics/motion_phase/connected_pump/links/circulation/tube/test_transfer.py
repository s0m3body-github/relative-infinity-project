"""Preserve the two-cycle imaging calibration and keep six separate readings."""
import unittest
import numpy as np


class Transfer(unittest.TestCase):
    def test_six_readings_and_old_camera(self):
        from . import camera, transfer
        x = np.arange(-30., 30., .05)
        shifts = np.array([0., .95, 1.99, 2.98, 3.95, 4.9, 5.3])
        cloud = np.exp(-.5*((x[None, :]-shifts[:, None])/5.)**2)
        q = transfer.evaluate("forward", x, cloud)
        np.testing.assert_allclose(q["positions"], shifts[1:], atol=.001)
        self.assertAlmostEqual(q["fit"], shifts[1:]@np.arange(1., 7.)/91, delta=.001)
        self.assertGreater(abs(q["fit"]-q["endpoint"]), .03)
        self.assertAlmostEqual(q["score"]["width"], .07)
        self.assertAlmostEqual(transfer.evaluate("sliding", x, cloud)["score"]["width"], .04)
        with self.assertRaises(ValueError):
            transfer.evaluate("forward", x, cloud[:3])
        self.assertAlmostEqual(camera.observe(x, cloud[:3], 3., 0.)["camera"], 1.99/2, delta=.001)

    def test_six_cycles_share_the_first_two(self):
        from . import evolve
        x, t, s, l = evolve.mesh(10, 6, .15, (20., 30.))
        E, U, w = evolve.initial(t+s+l, 10, 4)
        args = (x, t+s, 30., E[:4], U, 10, .25)
        for solver, controls in ((evolve.wave, (256,)), (evolve.local, (.22, 0.))):
            a = solver(*args, *controls, cycles=6)[0]
            self.assertEqual(len(a), 7)
            np.testing.assert_allclose(a[:3], solver(*args, *controls)[0], atol=1e-12)
