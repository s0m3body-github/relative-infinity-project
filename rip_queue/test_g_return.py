import unittest

import numpy as np
from quantum.electron_current.collision_light import readout, records
from .g_return import anchors, jsonable, polarimeter, projected_solve, transfer


class OrbitalReturn(unittest.TestCase):
    def test_jsonable_converts_numpy_scalars_and_arrays(self):
        import json

        value = jsonable({"integer": np.int64(4), "array": np.array([1.5, 2.5])})
        self.assertEqual(
            json.loads(json.dumps(value)), {"integer": 4, "array": [1.5, 2.5]}
        )

    def test_outgoing_complex_symmetric_system_and_incoming_eliminated_source(self):
        rng = np.random.default_rng(413)
        a = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
        a = a + a.T + 8 * np.eye(8)
        b = rng.normal(size=(8, 3)) + 1j * rng.normal(size=(8, 3))
        for rhs in (b, b[:, 0]):
            actual, checks = projected_solve(a, rhs, 5)
            np.testing.assert_allclose(actual, np.linalg.solve(a, rhs))
            self.assertLess(checks["relative_defect"], 1e-12)

    def test_transfer_only_moves_complex_outgoing_column(self):
        base = [[2, 1, [1.0, 2.0], [3.0, 4.0], 0.125]]
        donor = [[2, 1, [2.0, 4.0], [2.0, 0.0], 0.25]]
        changed = [[2, 1, [4.0, 2.0], [3.0, 3.0], 0.25]]
        result = transfer(base, [(0.5, donor, changed)])
        self.assertEqual(result, [[2, 1, [2.0, 1.0], [3.5, 5.5], 0.125]])
        with self.assertRaises(ValueError):
            transfer(base, [(1, donor, [[1, *changed[0][1:]]])])
        for energy in (16.5, 30, 50, 54.4, 100):
            for source, weight in anchors(energy):
                self.assertNotIn(source, (energy, 54.4))
                self.assertGreater(weight, 0)
            self.assertAlmostEqual(sum(w for _, w in anchors(energy)), 1)

    def test_green_only_transfer_preserves_held_source_and_exit(self):
        from .g_return import shifted_response
        from .interior_detector import encode

        def state(x):
            return {
                k: encode(np.full(shape, x, dtype=complex))
                for k, shape in (
                    ("incident", (1,)),
                    ("green", (1, 1)),
                    ("outgoing", (2, 1)),
                )
            }

        held, small, large = map(state, (2, 4, 10))
        shifted = shifted_response(held, [(0.5, small, large)], ("green",))
        np.testing.assert_array_equal(shifted["green"], [[5.0]])
        np.testing.assert_array_equal(shifted["outgoing"], [[2.0], [2.0]])
        np.testing.assert_array_equal(shifted["incident"], [2.0])

    def test_polarimeter_reads_published_direct_values_and_same_reference(self):
        packet = readout.archive(records.NOMINAL)
        rows = polarimeter(packet)
        self.assertEqual(len(rows), 27)
        r = next(r for r in rows if (r["angle"], r["channel"]) == (25, "P3"))
        self.assertEqual((r["observed"], r["sigma"]), (-0.307, 0.028))
        np.testing.assert_allclose(r["signed_sigma"], (r["prediction"] + 0.307) / 0.028)
