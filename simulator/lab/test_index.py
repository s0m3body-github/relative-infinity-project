"""The index sees relative imports and shared modules without executing them."""
import unittest
from unittest.mock import patch

from .catalogue import load
from .index import closure, imports, plan


class IndexTest(unittest.TestCase):
    def test_relative_and_absolute_imports(self):
        names = set(imports("example/area/study.py",
                            "from . import model\nfrom ..core import Foo\nimport math as m"))
        self.assertIn("example.area.model", names)
        self.assertIn("example.core", names)
        self.assertIn("math", names)

    def test_transitive_invalidation_through_a_cycle(self):
        edges = {"law": {"detector"}, "detector": {"law", "test"}, "test": {"study"}}
        self.assertEqual(closure(edges, ["law"]), {"law", "detector", "test", "study"})

    def test_shared_adapter_does_not_create_shared_physics(self):
        law = "simulator/lab/models.py"
        adapter = "simulator/lab/experiments.py"
        test = "simulator/lab/test_evidence.py"
        edges = {law: {adapter}, adapter: {test}}
        with patch("simulator.lab.index.python_index", return_value=(edges, {law, adapter, test})), \
                patch("simulator.lab.index.queue_index", return_value=({}, {})):
            report = plan(load(), [law])
        self.assertEqual(report["scientific"]["experiments"], ["emitter-ring.v1", "emitter-angle.v1"])
        self.assertFalse(report["scientific"]["measurements"])
        self.assertEqual(report["test_modules"], [test])
