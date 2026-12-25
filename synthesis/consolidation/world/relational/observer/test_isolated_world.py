"""Tests of the physical graph and the independent simultaneous evolution."""
import unittest
import numpy as np
from . import isolated_world as world
from . import isolation_ode as other


class Isolation(unittest.TestCase):
    def test_equal_budgets_and_fixed_links(self):
        for k in (1, 3):
            a, b = [world.prepare(n, k) for n in (0, 9)]
            for j in (0, 1, 2, 4):
                np.testing.assert_array_equal(a[j], b[j])
            self.assertEqual(len(a[0]), 27)
            self.assertEqual(len(a[4]), 26)
            self.assertAlmostEqual(world.totals(*a)[0], 37.+1./(k*k))
            self.assertAlmostEqual(world.totals(*b)[0], world.totals(*a)[0])
            self.assertAlmostEqual(sum(a[1]), 22.)
            self.assertAlmostEqual(world.totals(*a)[1], 26.)
            self.assertFalse(np.any(a[3][world.R,2:]))
            self.assertIn([4,world.B,0,0], a[4].tolist())
            self.assertEqual(sum(world.R in row[1:3] for row in a[4].tolist()), 3)

    def test_no_reset_preserves_sign(self):
        for n in (0, 9):
            state = world.prepare(n, 3, mode="unreset")
            self.assertNotIn([4,world.B,0,0], state[4].tolist())

    def test_mechanical_decision_and_common_future(self):
        for n, wanted in ((0,1./3), (9,0.), (18,1./3)):
            state = world.prepare(n, 3)
            cuts = world.cuts("nominal")
            y = other.integrate(state, cuts)
            self.assertAlmostEqual(y[-1,world.T,1].real, wanted, delta=1.e-7)
            np.testing.assert_allclose(y[1,0,:4], (0.,0.,1.,0.), atol=1.e-8)
            np.testing.assert_allclose(y[-1,0,:4], (0.,0.,.5, np.sqrt(.75)), atol=1.e-8)
            self.assertLess(abs(y[-1,world.R,1]),1.e-8)
            self.assertGreater(y[-1,world.B,0].real, y[-1,world.R,0].real+1)

    def test_auxiliary_reaction_for_nonreal_input(self):
        a = world.prepare(0, 3)
        x,p,m,z,edges = a
        x[world.S] = x[world.R]+.5
        z[world.R,3] = 1j
        f = other.rhs(0.,np.column_stack((x,p,z)).ravel(),m,edges).reshape(-1,6)
        self.assertGreater(abs(f[world.R,1]),.5)
        self.assertAlmostEqual(f[world.S,1].real, -f[world.R,1].real)
        before = p.copy()
        world.step(x,p,m,z,edges,1.e-6)
        np.testing.assert_allclose((p-before)/1.e-6,f[:,1],atol=1.e-5)
