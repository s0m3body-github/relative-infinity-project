import unittest
import numpy as np
from .shape_beams import scale, start_point, ENERGIES, candidates, PANELS, LAW
from .matrix_search import couplings


class BeamProtocols(unittest.TestCase):
    def test_refined_replay_keeps_one_witness_at_both_energies(self):
        from .absolute_replay import calibration
        low = calibration("refined-absolute", 50)
        reference = calibration("refined-absolute", 54.4)
        self.assertEqual(len(reference["strengths"]), 11)
        np.testing.assert_allclose(low["strengths"], np.asarray(reference["strengths"]) * np.sqrt(50 / 54.4))
        self.assertEqual(low["sha256"], reference["sha256"])
        self.assertEqual(calibration("joint-four", 50), calibration("joint-four", 54.4))

    def test_backward_calibrations_hold_out_whole_targets(self):
        from .shape_beams import targets
        for panel, expected in {
            "joint-four": ("34","36","angular","radial"),
            "reserve-angular": ("34","36","radial"),
            "reserve-radial": ("34","36","angular"),
        }.items():
            self.assertEqual(targets(panel), expected)
            self.assertEqual(ENERGIES[panel], (54.4,50))
            self.assertIn(panel, PANELS["backward"])
        self.assertEqual(targets("eight-fifty"), ("34","36"))

    def test_absolute_and_held_backward_panels(self):
        from .shape_beams import backward_rows, targets
        focal = [{"angle": a, "panel": "2s/2p"} for a in (30, 60, 90, 140)]
        absolute = [{"angle": 140, "panel": panel} for panel in
                    ("summed", "2s method 1", "2s method 2", "2p")]
        rows = [*focal, *absolute]
        self.assertEqual(backward_rows("absolute-140", rows, focal), focal + absolute)
        self.assertEqual(backward_rows("hold-140", rows, focal), focal[:-1])
        with self.assertRaises(ValueError):
            backward_rows("absolute-140", rows[:-1], focal)
        for panel in ("hold-140", "absolute-140"):
            self.assertEqual(targets(panel), targets("joint-four"))
        for law in LAW:
            np.testing.assert_array_equal(start_point("hold-140", law),
                                          start_point("calibration", law))

    def test_incoming_beam_calibration_embeds_without_williams_strengths(self):
        for law in LAW:
            mapped = start_point("calibration",law)*scale(law,100)
            for j in range(3):
                actual = couplings("spin-matrix",mapped[None],j)
                old = couplings("spin-exchange",np.array([candidates()["hundred"]["strengths"]]),j)
                np.testing.assert_allclose(actual,old,atol=1e-14)
        for panel in PANELS["calibration"]:
            self.assertFalse({50,54.4}.intersection(ENERGIES[panel]))

    def test_repair_keeps_original_eight_and_50_in_both_protocols(self):
        self.assertTrue(all({50,54.4} <= set(ENERGIES[p]) for p in PANELS["repair"]))
        for law in LAW:
            np.testing.assert_array_equal(start_point("repair",law),candidates()["eight"]["strengths"])
            self.assertEqual(scale(law,54.4),1)
