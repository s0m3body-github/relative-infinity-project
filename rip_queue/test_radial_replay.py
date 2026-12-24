import unittest
import numpy as np
from quantum.electron_current.collision_light import readout, records
from .exit_phase import PhaseFit
from . import radial_replay as replay


class Replay(unittest.TestCase):
    def test_select_only_by_training_with_size_and_norm_tie_breaks(self):
        def fit(size, x, w, y):
            return dict(
                coefficients=[x] * size, training=dict(worst=w, rms=w * 0.5), held=y
            )

        items = [
            fit(4, 1, 1.001, 100),
            fit(6, 1, 0.95, 70),
            fit(7, 0.1, 0.76, 75),
            fit(6, 0.5, 0.99, 0),
        ]
        self.assertIs(replay.choose(items), items[3])
        items[-1]["held"] = 999
        self.assertIs(replay.choose(items), items[3])

    def test_batch_fast_replay_agrees_including_signed_raw_detector(self):
        run = readout.archive(records.NOMINAL)
        rows = [
            dict(
                angle=10,
                channel=k,
                data=dict(observed=2.0, lower=1.0, upper=3.0),
                bars=1,
                reference=2.0,
            )
            for k in ("elastic", "excitation", "lam", "real", "imag", "s_over_p")
        ]
        model = PhaseFit(run, rows, 0, 9, "branch")
        x = np.random.default_rng(133).normal(size=(9, model.size))
        reference = np.array([model.evaluate(v)[0] for v in x])
        np.testing.assert_allclose(replay.batch(model, x), reference, atol=1e-12)
