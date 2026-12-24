"""Test both signed actions against the pre-existing nominal stellar integrations."""
import unittest
import json
import numpy as np


class Paired(unittest.TestCase):
    def test_signed_controls(self):
        from . import paired, forecast
        from ... import star
        for name in paired.PAIR:
            a=star.joint.configuration("primary")
            got=paired.solve(a,name,star.fit.START)[0]
            direct=forecast.stellar(name,"primary")
            np.testing.assert_allclose(got,direct["prediction"],rtol=0.,atol=.01)

    def test_repair_scope(self):
        from . import review
        from .. import mercury
        from . import law
        self.assertEqual(set(law.NEW)&set(mercury.SCALE),{"half"})
        self.assertEqual(json.loads((review.HERE/"repair.json").read_text())["total"],7)
