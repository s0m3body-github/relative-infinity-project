import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from . import reports, worker
from .data import save
from .store import Store
from .test_queue import PLAN


class ParentEvidence(unittest.TestCase):
    def test_scientific_gap_unlocks_only_after_every_parent_finishes(self):
        with TemporaryDirectory() as temp:
            root = Path(temp)
            store = Store(root / "queue.sqlite")
            parents = [store.submit(PLAN) for _ in range(2)]
            child = store.submit(PLAN | {"after": parents})
            outside = store.submit(PLAN)
            self.assertIsNone(store.claim(child))
            self.assertIn(outside, [r["id"] for r in store.ready()])
            with patch.object(reports.catalog, "STATE", root):
                for job in parents:
                    for _ in PLAN["steps"]:
                        step = store.claim(job)
                        store.settle(job, step["token"], {"ok": True, "verdict": "gap"})
                    save(root / "runs" / job / "evidence/read.json", {"signed": -0.1})
                self.assertEqual(store.claim(child)["id"], child)
                folder = root / "parents"
                worker.parent_evidence(store, parents, folder)
                self.assertEqual(
                    [x.stem for x in sorted(folder.glob("*.json"))], sorted(parents)
                )
                for p in parents:
                    self.assertEqual(
                        json.loads((folder / (p + ".json")).read_bytes()),
                        reports.bundle(store, p),
                    )

    def test_bad_dependencies_are_visible_and_do_not_block_other_work(self):
        with TemporaryDirectory() as temp:
            store = Store(Path(temp) / "queue.sqlite")
            parent = store.submit(PLAN)
            child = store.submit(PLAN | {"after": [parent]})
            store.action(parent, "cancel")
            store.ready()
            self.assertEqual(store.get(child)["status"], "failed")
            self.assertIn(parent, store.get(child)["detail"])
            with self.assertRaises((ValueError, KeyError)):
                store.submit(PLAN | {"after": ["0" * 32]})

    def test_recovered_parent_wakes_only_its_latest_waiting_children(self):
        with TemporaryDirectory() as temp:
            path = Path(temp) / "queue.sqlite"
            store = Store(path)
            parent = store.submit(PLAN)
            plan = dict(PLAN, after=[parent])
            first, stopped, replaced = [store.submit(plan) for _ in range(3)]
            step = store.claim(parent)
            store.settle(parent, step["token"], {"ok": False})
            store.ready()
            self.assertEqual(store.get(first)["status"], "failed")
            store.action(stopped, "pause")
            new = store.action(replaced, "restart")
            store.action(parent, "resume")
            for _ in PLAN["steps"]:
                step = store.claim(parent)
                store.settle(parent, step["token"], {"ok": True})
            store = Store(path)
            self.assertEqual({r["id"] for r in store.ready()}, {first, new})
            self.assertEqual(store.get(stopped)["status"], "paused")
            self.assertEqual(store.get(replaced)["status"], "cancelled")
            self.assertEqual([r["ok"] for r in store.receipts(parent)], [False, True, True])
