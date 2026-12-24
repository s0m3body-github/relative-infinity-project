"""One authenticated request persists a complete study, including reductions."""

import tempfile
from pathlib import Path
import unittest
from unittest.mock import patch
from . import studies
from .store import Store, Conflict
from .test_queue import PLAN

SPEC = dict(
    title="A pulse",
    stages=[
        dict(name="waves", recipe="pulse", grid={"axis": ["x", "y"], "n": [4, 8]}),
        dict(name="score", recipe="reduce", after=["waves"]),
    ],
)
REQ = dict(study="pulse-test", revision="main", key="wave-check")


class StudyTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.path = Path(temp.name) / "db"
        self.store = Store(self.path)
        self.enterContext(
            patch.object(studies, "catalogue", return_value={"pulse-test": SPEC})
        )
        self.enterContext(
            patch.object(studies.catalog, "revision", return_value="a" * 40)
        )
        self.plan = self.enterContext(
            patch.object(
                studies.catalog,
                "plan",
                side_effect=lambda r, v, p: dict(
                    PLAN, recipe=r, revision=v, parameters=p
                ),
            )
        )

    def test_submit_once_and_reopen(self):
        group = studies.submit(self.store, REQ)
        reopened = Store(self.path)
        self.plan.side_effect = AssertionError("retry must retain old work")
        self.assertEqual(studies.submit(reopened, REQ), group)
        with self.assertRaises(Conflict):
            studies.submit(reopened, dict(REQ, study="other"))
        check = studies.read(reopened, group)
        self.assertEqual(check["counts"], {"queued": 5})
        self.assertEqual(check["stages"][1]["jobs"][0]["waiting"], True)
        ids = [r["id"] for r in reopened.ready()]
        self.assertEqual(len(ids), 4)
        reducer = check["stages"][1]["jobs"][0]["id"]
        self.assertEqual(set(reopened.get(reducer)["plan"]["after"]), set(ids))
        reopened.action(ids[0], "cancel")
        reopened.ready()
        self.assertEqual(
            studies.read(reopened, group)["counts"],
            {"cancelled": 1, "queued": 3, "failed": 1},
        )

    def test_no_partial_insert(self):
        self.plan.side_effect = [PLAN, PLAN, ValueError("input missing")]
        with self.assertRaises(ValueError):
            studies.submit(self.store, REQ)
        self.assertFalse(self.store.list())
        with self.assertRaises(ValueError):
            studies.submit(self.store, dict(REQ, key=""))

    def test_bad_grid_and_cycles(self):
        for bad in [
            dict(grid={"j": []}),
            dict(grid={"j": list(range(513))}),
            dict(after=["waves"]),
            dict(after=["later"]),
            dict(grid={"n": [1, 1]}),
        ]:
            with self.assertRaises(ValueError):
                studies.expand(dict(SPEC, stages=[dict(SPEC["stages"][0], **bad)]))
