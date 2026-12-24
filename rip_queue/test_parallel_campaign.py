from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from . import parallel_campaign as campaign


class CampaignReplay(unittest.TestCase):
    def test_receipt_graph_and_resume_reuses_the_recorded_parent(self):
        class Queue:
            def __init__(self):
                self.bodies = []

            def json(self, route, body):
                self.bodies.append(body)
                return {"id": f"job{len(self.bodies)}"}

        pair = {
            "schema": 1,
            "attempts": 2,
            "summary": "b",
            "groups": [
                {
                    "recipe": "solve",
                    "revision": "1" * 40,
                    "parameter_columns": ["index"],
                    "rows": [["a", 0]],
                },
                {
                    "recipe": "read",
                    "revision": "2" * 40,
                    "parameter_columns": [],
                    "rows": [["b", "a"]],
                },
            ],
        }
        rows = list(campaign.plans(pair))
        with TemporaryDirectory() as temp, patch.object(campaign, "OUTPUT", Path(temp)):
            q = Queue()
            campaign.replay(q, rows, "test")
            self.assertEqual(q.bodies[1]["after"], ["job1"])
            self.assertEqual(len(q.bodies), 2)
            campaign.replay(q, rows, "test")
            self.assertEqual(len(q.bodies), 2)
            with self.assertRaises(ValueError):
                campaign.replay(q, rows, "test", "3" * 40)
        pair["groups"].reverse()
        with self.assertRaises(ValueError):
            list(campaign.plans(pair))
