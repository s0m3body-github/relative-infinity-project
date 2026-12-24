import unittest
import numpy as np
from . import schedule as s, tracks as t


class Response(unittest.TestCase):
    def test_constant_history(self):
        for k, r in s.load().items():
            D = np.array(r["bias"])
            np.testing.assert_allclose(D[0], 0, atol=1.0e-7)
            np.testing.assert_allclose(D[1], 0, atol=1.0e-7)
            self.assertLess(r["slope"], 0)
            self.assertLess(r["fixed"], r["free"])
            self.assertAlmostEqual(
                r["free"] ** 2,
                r["fixed"] ** 2 + (r["slope"] * r["theta"]) ** 2,
                places=6,
            )
        self.assertAlmostEqual(
            s.load()["early"]["slope"], t.archive.PROFILES["main"]["bias"][0], places=5
        )

    def test_experiment(self):
        from . import composite as c, refit as f, shared
        p=f.grid(2,5)
        I=lambda m:m*0+1.425
        trial=c.test(p,"alternate",I,13.85,5,"retained")
        old=shared.score(p,"alternate",I,13.85,5)
        self.assertAlmostEqual(trial["worked"]["earlier"],old["example_clock"],places=6)
        self.assertAlmostEqual(trial["worked"]["rows"]["nominal"]["fixed"],3587.62,delta=.03)
        self.assertLess(trial["worked"]["rows"]["nominal"]["fixed"],trial["worked"]["rows"]["unique"]["fixed"])
        self.assertGreater(trial["worked"]["rows"]["nominal"]["free"],trial["worked"]["intrinsic"])
        with self.assertRaises(ValueError):
            c.reduce([])
