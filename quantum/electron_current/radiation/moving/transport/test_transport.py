"""Controls on calibration, perturbed spectra, current and binding transport."""
import unittest
from math import sqrt

from . import model, precision


class TransportTest(unittest.TestCase):
    def test_energy_alone_and_frozen_weights(self):
        pair = model.Pair(.2, .02, 16, 4)
        control = pair.controls(1.)
        self.assertAlmostEqual(control["fit"][0], .72448257, delta=1e-8)
        self.assertAlmostEqual(control["fit"][1], .72299729, delta=1e-8)
        self.assertAlmostEqual(control["frozen"][0], .72632334, delta=1e-8)
        self.assertAlmostEqual(control["forward"][0], 1.39975257, delta=1e-8)
        state = pair.state(1.)
        self.assertAlmostEqual(state["energy"], 1.4001428291182751, delta=1e-11)
        self.assertAlmostEqual(state["rates"][2], .69992881956676, delta=1e-11)
        self.assertLess(state["probe_error"], 1e-7)

    def test_equal_masses_conceal_binding_error(self):
        pair = model.Pair(.5, .02, 16, 4)
        state = pair.state(1.)
        x, y, z = state["rates"]
        self.assertAlmostEqual(x, y, delta=1e-11)
        self.assertGreater(abs(z - pair.M/state["energy"]), 2e-7)

    def test_charge_requires_more_than_normalization(self):
        pair = model.Pair(.2, .02, 64, 4)
        for q in (0., .2, .5, 1.):
            row = pair.current(q)
            self.assertLess(abs(row["ward"]), 1e-9)
            self.assertLess(abs(row["form"] - model.triangle(q)), 1e-7)
            if q == .5:
                self.assertGreater(row["overlap"]/row["form"], 1.06)

    def test_pair_current_and_temporal_normalization(self):
        for law in ("space", "both"):
            pair = model.Pair(.2, .02, 4, 6, law)
            self.assertAlmostEqual(pair.current(0.)["form"], 1., delta=1e-10)
            r = pair.current(.5, rest=True)
            self.assertLess(abs(r["ward"]), 1e-9)
            self.assertGreater(abs(r["bare"]), 1e-9)
            self.assertAlmostEqual(r["q"]**2 - r["omega"]**2, .25, delta=1e-11)
            self.assertLess(pair.state(1.)["probe_error"], 1e-7)

    def test_unfitted_edge_term(self):
        self.assertGreater(precision.coefficients()[0], 0)
        pairs = [model.Pair(.2, .02, 16, 6, term)
                 for term in ("opposite", "plain", "space")]
        e = [pair.energy(1.) for pair in pairs]
        self.assertLess(e[0], e[1])
        self.assertLess(e[1], e[2])
        exact = sqrt(.98**2 + 1.)
        self.assertLess(abs(e[2] - exact), abs(e[1] - exact))

    def test_interchange(self):
        x, y = [model.Pair(m, .005, 8, 6, "space").state(.35) for m in (.2, .8)]
        self.assertAlmostEqual(x["energy"], y["energy"], delta=1e-11)
        for i, j in ((0, 1), (1, 0), (2, 2)):
            self.assertAlmostEqual(x["rates"][i], y["rates"][j], delta=1e-10)
