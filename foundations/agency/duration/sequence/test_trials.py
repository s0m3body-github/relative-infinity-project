"""Negative controls for counting repeats, matching and decoding the triggers."""

from itertools import permutations
import unittest

from . import trials


def marker(label="short/1", start=6300):
    return [
        ("trial_start", 0),
        ("stim/1", 100),
        ("stim/2", 300),
        ("stim/3", 656),
        ("stim/4", 1189),
        ("rp_on/3_item/" + label, 2400),
        ("response/onset/1", start),
        ("response/onset/2", 7100),
        ("response/onset/3", 7600),
        ("response/onset/4", 8300),
        ("feedback", 9100),
        ("trial_end", 10100),
    ]


class Reconstruct(unittest.TestCase):
    def test_code_and_early(self):
        for label, start, why in [
            ("short/1", 6690, "ok"),
            ("short/1", 6599, "early"),
            ("short/2", 6690, "stimulus"),
            ("long/1", 6690, "stimulus"),
        ]:
            row = trials.event(marker(label, start))
            self.assertEqual(row.reason, why)
            self.assertEqual(row.y, (0.41, 0.5, 0.7) if why == "ok" else ())

    def test_missing_and_extra(self):
        source = marker(start=6690)
        self.assertEqual(
            trials.event(source + [("missing_response", 9999)]).reason, "missing"
        )
        self.assertEqual(trials.event(source + [("response/onset/5", 9999)]).y, ())
        self.assertEqual(trials.event(source[:-2]).y, ())

    def test_only_first(self):
        true = trials.event(marker(start=6690))
        false = trials.event(marker())
        all_trials = [false] + [
            trials.Trial(key, (), (), "dummy") for key in trials.KEYS if key != true.key
        ]
        self.assertEqual(trials.choose(all_trials + [true])[0], false)
        self.assertEqual(trials.choose(all_trials + [true], last=True)[-1], true)
        self.assertEqual(trials.choose(all_trials[1:]), [])
        self.assertEqual(trials.choose(all_trials + [None]), [])

    def test_pair_and_scale_first(self):
        rows = [
            trials.Trial((i, p), p, p, "ok")
            for i in range(3)
            for p in permutations(range(3))
        ]
        flags = list(trials.opportunities(rows))
        self.assertEqual(tuple(map(sum, zip(*flags))), (9, 18, 6))
        self.assertEqual(flags[0], (True, True, True))
        self.assertEqual(flags[2], (False, True, True))
        self.assertEqual(flags[6], (True, True, False))
