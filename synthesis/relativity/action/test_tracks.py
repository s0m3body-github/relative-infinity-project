import unittest
import numpy as np
from . import beam, tracks as t, archive, epochs


class Tracks(unittest.TestCase):
    def test_old_profile(self):
        for solution in range(1, 5):
            q = beam.example(solution)
            ext = epochs.sky()[0, 277]
            v = t.inputs(q, ext)
            v[:, 13:-1] = 0
            # Reproduce the original profile in its numerical TDB convention.
            v[:, 8] += 3587.209208010151 - 3587.209152389763
            v[:, 11] += 5.104201079104066 - 5.104200999962419
            projected = t.stat(v, t.load()["main"], 8)
            data = np.array(
                [q["gamma"], q["observed"], q["zeta"], q["h3"], q["decay"] + ext]
            ).T
            np.testing.assert_allclose(
                projected, archive.stat(data, archive.PROFILES["main"]), atol=1e-6
            )

    def test_projection(self):
        q = beam.example(2)
        r = t.load()["main"]
        v = t.inputs(q, epochs.sky()[0, 277])
        x = t.calibrate(v, r)
        np.testing.assert_allclose(t.stat(v, r, 8), t.stat(x, r), atol=1e-7)
        self.assertGreaterEqual(t.stat(v, r)[0], t.stat(v, r, 8)[0])
        base = t.origin(q["decay"] + epochs.sky()[0, 277])
        np.testing.assert_allclose(t.displacement(base, base), 0)
        np.testing.assert_allclose(
            t.displacement(base + t.TRANSFORM.sum(axis=0), base), 1
        )

    def test_tied(self):
        from . import tied

        v = tied.score(beam.example(2))["13.85"]
        self.assertLess(v["central"]["released"], 11.071)
        self.assertGreater(v["central"]["linked"], 22.36)
        self.assertGreater(v["central"]["frozen"], v["central"]["linked"])
        with self.assertRaises(ValueError):
            tied.reduce([])

    def test_refit(self):
        from . import refit

        p = refit.grid(2, 5)
        u = np.zeros((len(p["x"]), 8))
        I = lambda m: m * 0 + 1.425
        q, rate, y = refit.model(p, "alternate", I, u, 13.85, True)
        np.testing.assert_allclose(y, t.inputs(q, epochs.sky()[0, 277]))
        for j, (a, b) in enumerate([(0, 0), (-2, -2), (-2, 2), (2, -2), (2, 2)]):
            u[:, 0] = a
            u[:, 1] = b
            np.testing.assert_allclose(refit.external(u, 13.85), epochs.sky()[j, 277])
        r = refit.trial(p, "alternate", I, 13.85, "moving", 5)
        self.assertTrue(r["prior"]["linked"] < 11.1)
        self.assertTrue(max(map(abs, r["prior"]["u"])) <= 2)
        with self.assertRaises(ValueError):
            refit.reduce([])
