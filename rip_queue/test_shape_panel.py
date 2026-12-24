import unittest
import numpy as np

from . import shape_panel as shape
from .matrix_search import couplings


class ShapePanel(unittest.TestCase):
    def test_withheld_component_and_six_original_readings(self):
        names = [(100, "excitation"), (100, "s_over_p"), (20, "two_s"),
                 (30, "s_over_p"), (90, "s_over_p"), (140, "s_over_p"),
                 (90, "two_p"), (60, "s_over_p")]
        record = dict(energy=54.4, rows=[
            dict(angle=a, channel=c, panel="2s method 2" if a == 20 else c, bars=1,
                 data=dict(observed=2, lower=1, upper=3)) for a, c in names])
        for p, omitted in zip(shape.PROTOCOLS, [set(), {names[-2]}, {names[-1]}]):
            use = shape.training_rows(record, p)
            self.assertEqual({(r["angle"], r["channel"]) for r in use}, set(names) - omitted)

    def test_known_solution_embeds_in_larger_family(self):
        for j in range(3):
            np.testing.assert_array_equal(
                couplings("spin-node", shape.SIX_FIT[None, :], j),
                couplings("spin-matrix", shape.previous_start("spin-matrix")[None, :], j))

    def test_freeze_requires_all_seeds_and_uses_only_training(self):
        group = [dict(job=["hold-absolute", "spin-node", 2, i], score=i + 1,
                      held=0 if i else 900) for i in range(shape.SHARDS)]
        self.assertIs(shape.family_winner(group, "hold-absolute", "spin-node", 2), group[0])
        with self.assertRaises(ValueError):
            shape.family_winner(group[:-1] + group[:1], "hold-absolute", "spin-node", 2)
