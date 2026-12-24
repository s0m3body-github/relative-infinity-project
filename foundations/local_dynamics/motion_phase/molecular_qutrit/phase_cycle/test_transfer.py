import unittest
import numpy as np
from ..broadening import pulses
from . import transfer


class PhasePlacements(unittest.TestCase):
    def test_against_complete_phase_shifted_pulse_program(self):
        ds = np.array([-0.71, 0.0, 0.31]), np.array([0.21, 0.0, -0.43])
        for route, seq, a in [("A", pulses.A, 1), ("B", pulses.B, 0)]:
            full = pulses.PREP["12"] + seq
            for placement, index in transfer.PLACEMENTS.items():
                values = transfer.readings(ds, full, a, index)
                for angle, pred in zip(transfer.ANGLES, values, strict=True):
                    raw = full.copy()
                    t, g, p = raw[index]
                    raw[index] = (t, g, p + angle / 180)
                    v = pulses.propagate(*ds, raw, 0.54)[:, :, 0]
                    np.testing.assert_allclose(
                        pred, abs(v[:, a]) ** 2 - abs(v[:, a + 1]) ** 2, atol=2e-14
                    )
                for deg in [2] if placement == "interior" else [1, 2]:
                    np.testing.assert_allclose(
                        transfer.reconstruct(values, deg), values[0], atol=2e-14
                    )
                if placement == "terminal":
                    np.testing.assert_allclose(values[:, 1], values[0, 1], atol=2e-14)

    def test_middle_pulse_can_reverse_inferred_sign(self):
        # Prepare |+x>, rotate by pi at variable phase, then measure X.
        # The signed response is cos(2*theta), including on exact resonance.
        full = [(0, 0.5, -0.5), (0, 1, 0), (0, 0.5, 0.5)]
        ds = np.zeros(1), np.zeros(1)
        vals = transfer.readings(ds, full, 0, 1)
        self.assertAlmostEqual(abs(vals[0, 0]), 1.0)
        self.assertAlmostEqual(transfer.reconstruct(vals, 1)[0], -vals[0, 0])
        self.assertAlmostEqual(transfer.reconstruct(vals, 2)[0], vals[0, 0])

    def test_all_original_channels_and_tomography_tips(self):
        from . import archive
        from ..broadening import controls, forecast
        from ..pairing import response

        keys = archive.channels()
        self.assertEqual(len(keys), 84)
        ds = np.array([0.31, -0.27]), np.array([-0.45, 0.58])
        meas = forecast.inputs()
        extended = archive.native(ds, "center", 0.54, keys, meas)
        original = response.local(*ds, 0.54, "center", meas)
        old = [("plain", s, k) for s in ("0", "1", "2") for k in controls.ANALYZERS]
        old += [
            (r, s, k)
            for r, k in (("A", "1122"), ("B", "0011"))
            for s in archive.records.STATES
        ]
        np.testing.assert_allclose(
            extended[:, [keys.index(k) for k in old]], original, atol=2e-14
        )
        # Directly concatenate the preparation, route and native storage rotation.
        for j, (r, s, k) in enumerate(keys):
            a, tip = controls.ANALYZERS[k]
            v = pulses.propagate(*ds, pulses.PREP[s] + archive.ROUTES[r] + tip, 0.54)[
                :, :, 0
            ]
            np.testing.assert_allclose(
                extended[1, j], abs(v[:, a]) ** 2 - abs(v[:, a + 1]) ** 2, atol=2e-14
            )
