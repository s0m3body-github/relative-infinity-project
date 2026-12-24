"""Offline scheduler protocol checks. No request leaves this process."""

import json
from pathlib import Path
from unittest import TestCase, mock
from tempfile import TemporaryDirectory
from . import queue as q, study as s
from rip_queue import catalog, studies


class Queue(TestCase):
    def test_graph(self):
        for name in q.NAMES:
            tree = q.HERE.parents[2] / "rip_queue"
            graph = json.loads((tree / "studies" / (name + ".json")).read_bytes())
            grid = studies.expand(graph)
            self.assertEqual(len(grid), 109)
            self.assertEqual(
                {
                    (p["law"], p["shape"], p["radius"])
                    for _, r, p, _ in grid
                    if r == name
                },
                set(s.GRID),
            )
            self.assertEqual(grid[-1][1], name + "-score")
            for _, r, p, _ in grid:
                recipe = json.loads((tree / "recipes" / (r + ".json")).read_bytes())
                self.assertEqual(catalog.parameters(recipe["parameters"], p), p)

    def test_retry(self):
        rev = "a" * 40

        def fake(cmd, *args):
            if cmd == "start":
                self.assertEqual(args[1:], ("--revision", rev))
                return {"id": args[0]}
            self.assertEqual(cmd, "studies")
            if args == ("--json",):
                return dict(templates=[dict(name=k) for k in q.NAMES])
            return dict(
                id=args[0],
                revision=rev,
                study=args[0],
                total=109,
                stages=[
                    dict(name="stars", jobs=[{}] * 108),
                    dict(name="evaluation", jobs=[dict(id="end")]),
                ],
            )

        s.BUILD.mkdir(exist_ok=True, parents=True)
        with TemporaryDirectory(dir=s.BUILD) as folder, mock.patch.object(
            q, "JOURNAL", Path(folder) / "receipt.json"
        ), mock.patch.object(q, "client", fake), mock.patch("builtins.print"):
            q.launch(rev)
            old = q.JOURNAL.read_bytes()
            q.launch(rev)
            self.assertEqual(q.JOURNAL.read_bytes(), old)
            self.assertEqual(set(json.loads(old)), set(q.NAMES))
            with self.assertRaises(ValueError):
                q.launch("b" * 40)
