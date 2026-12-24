from pathlib import Path
import tempfile
import unittest

from . import capacity, memory_review


class OwnerMemoryReview(unittest.TestCase):
    def test_soft_throttling_and_a_transient_hard_hit_do_not_trigger(self):
        cap = 40 * capacity.GIB
        v = dict(
            memory=cap,
            memory_full_avg60=28.0,
            memory_events=dict(high=4_000_000, max=0, oom_kill=0),
        )
        self.assertIsNone(memory_review.cause(v, cap))
        v["memory_events"]["max"] = 4
        self.assertIsNone(memory_review.cause(dict(v, memory_full_avg60=0.0), cap))
        self.assertIsNone(memory_review.cause(dict(v, memory=cap // 2), cap))
        self.assertEqual(
            memory_review.cause(v, cap), "hard-limit hits under memory pressure"
        )
        self.assertEqual(
            memory_review.cause({"memory_events": {"oom_kill": 1}}, cap),
            "out-of-memory event",
        )

    def test_report_survives_exit_and_an_oom_can_supersede_the_first_sample(self):
        with tempfile.TemporaryDirectory() as tmp:
            state = Path(tmp)
            row = dict(
                id="a" * 32,
                step=0,
                plan=dict(recipe="hex-incident", parameters=dict(grid="joint", j=24)),
            )
            stats = dict(
                peak=40 * capacity.GIB,
                memory_events=dict(max=40),
                memory_full_avg60=25.0,
            )
            self.assertIsNone(memory_review.latest(state))

            def report(reason):
                memory_review.record(
                    state, row, reason, stats, 40 * capacity.GIB, 48 * capacity.GIB
                )
                return memory_review.latest(state)

            a = report("hard-limit hits under memory pressure")
            self.assertEqual(report(a["reason"]), a)
            stats["memory_events"]["oom_kill"] = 1
            b = report("out-of-memory event")
            self.assertEqual(
                (b["parameters"], b["memory_events"]["oom_kill"]),
                (row["plan"]["parameters"], 1),
            )
            self.assertEqual(report(a["reason"]), b)
            self.assertEqual(len(list((state / "memory-reviews").iterdir())), 1)
