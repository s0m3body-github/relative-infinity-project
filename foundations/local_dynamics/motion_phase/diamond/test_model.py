import json
import unittest

import numpy as np

from . import finite, model, overlap, reduced, study


class SpinCalculations(unittest.TestCase):
    def test_reciprocity_at_finite_detuning_and_decay(self):
        params = [4.1, 1.57, 0.81, 2.2, 0.045]
        times = [0.06, 0.23, 0.327]
        terms = overlap.forecast(params, times)
        direct = model.populations(params, 2 * np.array(times), [])[0]
        np.testing.assert_allclose(direct, terms[:, :2].sum(axis=1), atol=1e-12)

    def test_five_real_coordinates_cover_both_sequences(self):
        data = json.loads((study.HERE / "fixture.json").read_text())
        drive, field, offset, hyperfine, decay = data["reduced_parameters"]
        params = list(map(float, [drive, field, offset, hyperfine, decay]))
        waits = np.arange(1, 201) * 0.01
        p, w = model.populations(params, study.TIME, waits)
        r, s = reduced.populations(params, study.TIME, waits)
        np.testing.assert_allclose(r, p, atol=2e-12, rtol=0)
        np.testing.assert_allclose(s, w, atol=2e-12, rtol=0)
        enclosures = finite.intervals(drive, field, hyperfine, decay)
        for (lo, hi), val in zip(enclosures, p):
            self.assertLessEqual(float(lo), val)
            self.assertGreaterEqual(float(hi), val)

    def test_finite_detuning_leaves_the_reduction(self):
        with self.assertRaises(ValueError):
            reduced.populations([4, 1, 0.1, 2, 0.04], [1.0], [])
