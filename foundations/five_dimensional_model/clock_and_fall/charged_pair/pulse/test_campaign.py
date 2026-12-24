"""Integrity checks for the distributed spatial and material studies."""

import unittest
from . import campaign as c


class Studies(unittest.TestCase):
    def test_graph(self):
        for study, count in [("spatial", 384), ("support", 320), ("refinement", 108)]:
            panels = c.design(study)
            grid = [
                tuple(sorted(p.items())) for g in panels.values() for p in c.expand(g)
            ]
            self.assertEqual(len(set(grid)), count)
            self.assertEqual(len(grid), count)
            self.assertLessEqual(len(grid) + len(panels) + 1, 512)
            with self.assertRaises(ValueError):
                c.combine(study, [])

    def test_replay_one_panel(self):
        from . import modes as m

        study = "refinement"
        panel = "replay-64"
        grid = c.design(study)[panel]
        packets = []
        for p in c.expand(grid):
            w = m.run(
                p["n"],
                float(p["radius"]),
                p["power"],
                p["frequency"],
                float(p["speed"]),
                p["mode"],
                p["temporal"],
                p["rule"],
            )
            packets.append((p, {"wave.json": w}))
        out = c.assess(study, panel, packets)
        self.assertTrue(out["integrity"])
        self.assertLess(max(r["replay_error"] for r in out["rows"]), 1e-10)
        with self.assertRaises(ValueError):
            c.assess(study, panel, packets[:-1])
        with self.assertRaises(ValueError):
            c.assess(study, panel, packets[:-1] + packets[:1])

    def test_graph_bindings_and_final_scores(self):
        import json
        from pathlib import Path
        from rip_queue import catalog, studies

        root = Path("rip_queue")
        for study in c.STUDIES:
            spec = json.loads((root / "studies" / f"pulse-{study}.json").read_text())
            graphs = c.design(study)
            inputs = {}
            panels = []
            for name, recipe, params, after in studies.expand(spec):
                desc = json.loads((root / "recipes" / f"{recipe}.json").read_text())
                self.assertEqual(params, catalog.parameters(desc["parameters"], params))
                self.assertEqual(desc["steps"][0]["module"], c.__name__)
                if not after:
                    self.assertEqual(recipe, c.recipe(study, params["n"]))
                    inputs.setdefault(name, []).append((params, None))
                elif recipe == "pulse-mode-panel":
                    group = params["panel"]
                    self.assertEqual(after, [group])
                    c.require_grid(inputs[group], graphs[group])
                    rows = [
                        dict(
                            params=p,
                            ok=True,
                            relative=dict.fromkeys(c.solve.SENSORS, 0.007),
                            signed=dict.fromkeys(c.FIELDS, [0.0, 1.0]),
                            peaks=dict.fromkeys(c.FIELDS, 1.0),
                            integral=1.0,
                            worst=0.007,
                            old=None,
                            delayed=True,
                            resolved=True,
                            receiver={"synchronized": True},
                            early=0.0,
                            energy_error=0.0,
                            gauss=0.0,
                        )
                        for p, _ in inputs[group]
                    ]
                    panels.append((params, {"panel.json": dict(rows=rows)}))
                else:
                    self.assertEqual(set(after), {"read-" + g for g in graphs})
                    result = c.combine(study, panels)
                    self.assertTrue(result["all_below"])
                    self.assertEqual(
                        len(result["sequences"]),
                        {"support": 160, "spatial": 192, "refinement": 96}[study],
                    )
                    json.dumps(result, allow_nan=False)
