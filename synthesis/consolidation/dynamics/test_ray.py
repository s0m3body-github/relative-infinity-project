"""Compare moving endpoints with direct timing, allowing no new pulse fit."""
import unittest
from . import ray


class Ray(unittest.TestCase):
    def test_direct_and_differential(self):
        for direction in ("out","in"):
            r = ray.trace("rep1",0,"boost",direction,"single",200)
            self.assertLess(r["frequency_error"],1e-6)
            self.assertLess(r["lost"],1e-12)
            self.assertLess(r["one_error"],.03)
            self.assertLess(r["return_error"],.03)
            self.assertLess(r["amplitude_error"],.005)
            self.assertGreater(max(abs(v) for v in r["echo"]),.01)

    def test_preserve_adverse_sign(self):
        a,b = [ray.trace("rep1",0,k,"out","single",400) for k in ("boost","bare")]
        self.assertLess(b["one"][73]-a["one"][73],-.2)
        self.assertGreater(b["endpoint"][73]-a["endpoint"][73],.03)
