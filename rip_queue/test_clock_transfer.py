import unittest


class ClockTransfer(unittest.TestCase):
    def test_signed_drift_of_four_original_histories_and_reference(self):
        from .clock_transfer import clock_scores

        slopes = (-7.08815298, 1.67716334, -4.98812127, -0.68501136, 0)
        readings = [clock_scores(value) for value in slopes]
        self.assertEqual(
            [row["primary"]["passes"] for row in readings],
            [False, True, False, True, True],
        )
        self.assertTrue(all(row["free_era"]["passes"] for row in readings))
        self.assertAlmostEqual(readings[-1]["primary"]["residual"], -0.37445284)
        self.assertAlmostEqual(readings[0]["primary"]["pull"], -3.36615, places=3)

    def test_conditional_fall_uses_the_same_field_and_fixed_reference(self):
        from .clock_transfer import flight_score

        quiet = flight_score(0)
        positive = flight_score(0.01)
        self.assertTrue(quiet["passes"])
        self.assertFalse(positive["passes"])
        self.assertEqual(positive, flight_score(-0.01))
        self.assertGreater(positive["residual"], 0)

    def test_paired_successes_require_one_draw_and_both_resolutions(self):
        from .clock_transfer import paired

        def result(six, independent_clock, fall):
            return dict(
                six=six,
                clocks={"primary": {"passes": independent_clock}},
                flight={"passes": fall},
            )

        yes, no = result(True, True, True), result(True, False, True)
        force = result(True, True, False)
        sample = {
            128: {
                "nominal": {"field": yes, "reference": no},
                "fine": {"field": yes, "reference": no},
            },
            129: {
                "nominal": {"field": yes, "reference": yes},
                "fine": {"field": no, "reference": yes},
            },
            130: {
                "nominal": {"field": force, "reference": yes},
                "fine": {"field": force, "reference": yes},
            },
        }
        counts = paired(sample, "field")
        self.assertEqual(counts["six"]["both"], [128, 129, 130])
        self.assertEqual(counts["seven"]["field_only"], [128])
        self.assertEqual(counts["seven"]["reference_only"], [129])
        self.assertEqual(counts["seven"]["both"], [130])
        self.assertEqual(counts["eight"]["reference_only"], [129, 130])
