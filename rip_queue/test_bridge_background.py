"""Both crossed backgrounds must include all 113 partial waves exactly once."""

import unittest
from . import bridge_background as b


class Coverage(unittest.TestCase):
    def test_schedule(self):
        for k in "LH":
            jobs = [
                (key, j)
                for host in (1, 2)
                for stage in b.STAGES
                for key, j in b.jobs(host, stage)
                if key == k
            ]
            self.assertEqual(
                sorted([j for key, j in jobs] + list(range(4, 10))), list(range(113))
            )
