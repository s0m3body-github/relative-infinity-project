"""Externally fixed checks and synthetic controls, run on the workers."""
import unittest
import numpy as np


class Delft(unittest.TestCase):
    def test_published_selection(self):
        from .bell import trial_record, summarize
        for campaign, n, k, s in (("1", 245, 196, 2.42), ("2", 300, 237, 2.35)):
            out = summarize(trial_record(campaign, 0, 3700))
            self.assertEqual((out["n"], out["wins"]), (n, k))
            self.assertAlmostEqual(out["S"], s, delta=.006)
            if campaign == "1":
                self.assertEqual(out["minus"]["settings"], [53, 79, 62, 51])

    def test_local_vertices(self):
        from .bell import vertices
        for plus in (False, True):
            self.assertEqual(sorted(vertices(plus)), [1]*8 + [3]*8)


class Pairs(unittest.TestCase):
    def test_population_intersection(self):
        from .pairs import read, population_box
        _, pop, _ = read("e")
        self.assertGreater(pop[:,0].sum(),1.004)
        self.assertFalse(population_box(pop,0)["feasible"])
        self.assertTrue(population_box(pop,1)["feasible"])
        self.assertTrue(population_box(read("f")[1],1)["feasible"])

    def test_product_and_bell(self):
        from .pairs import analyze
        t = np.linspace(-np.pi, np.pi, 25)[:-1]
        for c in (.5, .96):
            model = analyze(t, c*np.sin(2*t), np.full(len(t), .01),
                            np.full(len(t), .02), False)
            self.assertAlmostEqual(model["contrast"], c)
            self.assertGreater(model["lower"], c-.04)
            self.assertLessEqual(model["lower"], c)
        # A first harmonic must not leak into a fitted second harmonic.
        self.assertAlmostEqual(analyze(t, np.sin(t), t*0+.1, t*0+.1, True)["contrast"], 0)

    def test_old_splits(self):
        from .pairs import read
        for panel, count, actual, sim in (("e",20,.318,.128), ("f",17,.109,.122)):
            _, _, old = read(panel)
            self.assertEqual(old["count"], count)
            self.assertAlmostEqual(old["two"], actual, delta=.0006)
            self.assertAlmostEqual(old["sim"], sim, delta=.0006)


class Loop(unittest.TestCase):
    def test_signed_control_and_trace(self):
        from .loop import propagate, reference, dephase
        t = np.array([0, 50, 100, 200])
        for phase in (-1, 0, 1):
            rho = propagate(128, 0, phase, 1, t)
            self.assertAlmostEqual((rho[2,2,2]-rho[2,1,1]).real, phase*.993066, delta=1e-6)
            np.testing.assert_allclose(rho[:,2,:2], 0, atol=1e-13)
            self.assertGreater(np.abs(reference(phase, 1, t)[1,0,2]), .08)
            np.testing.assert_allclose(rho.trace(axis1=1,axis2=2), 1, atol=2e-12)
        rho = propagate(16, 5, 1, 3, t)
        self.assertGreater(abs(rho[1,2,1]), .1)
        np.testing.assert_allclose(dephase(rho).diagonal(axis1=1,axis2=2),
                                   rho.diagonal(axis1=1,axis2=2))
        self.assertGreaterEqual(np.linalg.eigvalsh(rho).min(), -1e-12)
