"""Checks on the Hamiltonian, the deliberately missing reaction and the observer."""
import unittest
import numpy as np
from . import local, local_fd, local_score


class Interaction(unittest.TestCase):
    def setUp(self):
        self.n = 32
        self.x = np.arange(-32*self.n, 32*self.n)/self.n
        self.ops = local.Fourier(self.x.size, self.n)
        self.args = (.5, 1., 1.5, 1., 1/3)

    def test_stationary_and_dark(self):
        state = local.prepare(self.x, "quiet")
        for rates in (self.ops.rhs(state, *self.args), local_fd.rhs(state, self.n, *self.args)):
            for rate, value in zip(rates[:2], state[:2]):
                self.assertLess(np.max(abs(rate+1j*np.cos(.85)*value)), 2e-8)
            self.assertEqual(np.max(abs(np.array(rates[2:]))), 0.)

    def test_same_rest_and_receiver(self):
        for name in ("p0", "p1", "plus", "minus"):
            u, v, f, pi, q, s = local.prepare(self.x, name)
            self.assertAlmostEqual(float(np.sum(abs(u)**2+abs(v)**2)/self.n),
                                   3.4, delta=1e-12)
            self.assertEqual(q[self.x == 1].item(), 0.)
            self.assertAlmostEqual(q[self.x == -1.5].item(), 3.)
            self.assertAlmostEqual(u[:, self.x == 0].sum(), 2*np.sin(.425))
            self.assertTrue(np.all(f == 0) and np.all(s == 0) and np.all(pi == 0))

    def test_reciprocal_and_one_way(self):
        x = self.x
        y = local.prepare(x, "p1")
        y[2][:] = .2
        y[1][1] *= 1j
        response = self.ops.rhs(y, *self.args)
        one_way = self.ops.rhs(y, *self.args, reciprocal=False)
        self.assertTrue(all(np.array_equal(a,b) for i,(a,b) in enumerate(
            zip(response, one_way)) if i != 3))
        reaction = response[3]-one_way[3]
        self.assertAlmostEqual(reaction[x == 0].item(), .4*(2*np.sin(.425))**2)
        for a,b in zip(response, local_fd.rhs(y,self.n,*self.args)):
            np.testing.assert_allclose(a[...,4:-4], b[...,4:-4], atol=2e-8)

    def test_signed_coupled_energy_variation(self):
        # A nonstationary periodic state with nonzero first variations of all couplings.
        t = self.x * (np.pi/8)
        u = np.array([.3*np.exp(2j*t), .4*np.sin(t)+.1j])
        v = np.array([.2*np.cos(t), .7j*np.cos(t)-.3])
        y = (u, v, .3*np.cos(t), .4*np.sin(2*t), .1*np.sin(t), .3*np.cos(t))
        def rate(reciprocal):
            dy = self.ops.rhs(y,*self.args,reciprocal=reciprocal)
            def val(h):
                z = tuple(a+h*b for a,b in zip(y,dy))
                return local.totals(z,self.ops,*self.args)["H"]
            return (val(1e-5)-val(-1e-5))/2e-5
        self.assertAlmostEqual(rate(True),0.,delta=2e-8)
        self.assertGreater(abs(rate(False)),.001)

    def test_fourier_normalization(self):
        x = self.x*np.pi/8
        np.testing.assert_allclose(self.ops.dx(np.sin(x)),np.pi/8*np.cos(x),atol=1e-12)

    def test_integral(self):
        y = np.arange(9.)/8
        self.assertAlmostEqual(local.simpson(y**3,1/8),.25)

    def test_threshold_equality(self):
        self.assertEqual(local_score.status(2.,0.,1.),"overlap")
        self.assertEqual(local_score.status(2.,.1,1.),"open")
        self.assertEqual(local_score.status(2.5,.1,1.),"disjoint")
