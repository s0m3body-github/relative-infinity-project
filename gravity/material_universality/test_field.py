"""Exact stencil and source checks in the project's gravitational field environment."""

import unittest
from fractions import Fraction


class FieldUniversality(unittest.TestCase):
    def test_vertex_displacements_and_auxiliary_edge_block(self):
        from .field import certificate

        for tilt in (1, -1):
            r = certificate(tilt)
            self.assertEqual(r["gauge_nonzero_coefficients"], 0)
            self.assertEqual(r["uniform_rank"], 4)
            self.assertEqual(r["metric_nullity"], 10)
            self.assertGreater(r["stencil_terms"], 100)
            self.assertGreater(r["translation_offsets"], 1)
            self.assertGreater(Fraction(r["phase_radius"]), 0)
            self.assertLessEqual(Fraction(r["neumann_product"]), Fraction(1, 2))
            self.assertEqual(r["stationary_metric_rank"], 6)
            self.assertEqual(r["null_metric_rank"], 4)

    def test_local_edge_observer_distinguishes_curvature_from_lapse(self):
        from .field import local_observer

        for tilt in (1, -1):
            r = local_observer(tilt)
            self.assertEqual(r["independent_edges"], 63)
            self.assertEqual(r["metric_jets"], 50)
            self.assertEqual(r["finite_jet_mismatch"], 0)
            self.assertNotEqual(Fraction(r["vacuum_tidal_readout"]), 0)
            self.assertEqual(r["tidal_augmented_rank"], r["displacement_rank"] + 1)
