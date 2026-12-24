import json
from pathlib import Path
import shutil
import tempfile
import unittest

from . import replica_archive as backup
from .data import save
from .restore_queue import restore, unpack
from .store import Store
from .test_queue import PLAN


class RecoveryTests(unittest.TestCase):
    def test_a_missing_object_cannot_reuse_a_cached_capture(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            name = "a"*64 + ".tar.zst"
            cache = {"run": [["completed", 1, 0, 0], name], "input": name}
            for key in cache:
                self.assertIsNone(backup.cached_archive(cache, key, root))
            (root/name).touch()
            for key, entry in cache.items():
                self.assertEqual(backup.cached_archive(cache, key, root), entry)

    def test_backup_captures_wal_and_preserves_a_committed_step(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            store=Store(root/"live")
            with store.connection() as reader:
                reader.execute("BEGIN")
                reader.execute("SELECT id FROM runs").fetchall()
                job=store.submit(PLAN)
                claim=store.claim(job)
                store.settle(job,claim["token"],{"ok":True})
                backup.sql_snapshot(store.path,root/"cold")
            cold=Store(root/"cold")
            self.assertEqual(cold.get(job)["step"],1)
            self.assertEqual(cold.receipts(job),[dict(step=0,ok=True)])

    @unittest.skipUnless(shutil.which("zstd"), "requires the recovery zstd executable")
    def test_interrupted_pull_preserves_the_previous_verified_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp)
            source=root/"source"
            objects=root/"objects"
            source.mkdir()
            objects.mkdir()
            (source/"evidence").write_text("verified result")
            (source/"in-jail").symlink_to("/inputs/data")
            pack=backup.archive(objects,source,["evidence","in-jail"])
            manifest=dict(host="brain",runs={"example":pack},at=1)
            save(root/"latest.json",manifest)
            backup.verify(root,root/"cache")
            unpack(objects,pack,root/"restored")
            self.assertEqual((root/"restored/evidence").read_text(),"verified result")
            self.assertTrue((root/"restored/in-jail").is_symlink())
            save(root/"latest.json",dict(manifest,at=2,git="a"*64+".tar.zst"))
            with self.assertRaises(FileNotFoundError):
                backup.verify(root,root/"cache")
            self.assertEqual(json.loads((root/"verified.json").read_bytes()),manifest)
            save(root/"latest.json",manifest)
            (objects/pack).write_bytes(b"damaged")
            with self.assertRaises(ValueError):
                backup.verify(root,root/"cache")

    @unittest.skipUnless(shutil.which("zstd"), "requires the recovery zstd executable")
    def test_selected_receipts_restore_before_the_bulk_generation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            objects = root / "objects"
            objects.mkdir()
            store = Store(root / "live.sqlite")
            job = store.submit(dict(PLAN, steps=[PLAN["steps"][0]]))
            claim = store.claim(job)
            store.settle(job, claim["token"], {"ok": True, "verdict": "pass"})
            backup.sql_snapshot(store.path, root / "queue.sqlite")
            output = root / job / "evidence"
            output.mkdir(parents=True)
            save(output / "score.json", {"value": 7})
            manifest = dict(host="brain", at=1, runs={job: backup.archive(objects, root, [job])},
                            database=backup.archive(objects, root, ["queue.sqlite"]))
            save(root / "pending.json", manifest)
            target = root / "replay"
            restored = restore(root, target, job, evidence_only=True)
            self.assertTrue(restored["evidence_only"])
            clone = Store(target / "queue/queue.sqlite")
            self.assertEqual(clone.get(job), store.get(job))
            self.assertEqual(clone.receipts(job), store.receipts(job))
            self.assertEqual((target / "queue/runs" / job / "evidence/score.json").read_bytes(),
                             (output / "score.json").read_bytes())
            with self.assertRaises(FileNotFoundError):
                restore(root, root / "full-copy")
            self.assertFalse((root / "full-copy").exists())
