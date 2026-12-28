"""An instrument at a physical port cannot read a serialization decision."""
import unittest

from simulator.causal import Gate, audit, local, serial, partition
from simulator.present.order import experiment, contrast, probe, laws
from simulator.present.train import Train


class Orders(unittest.TestCase):
    def test_orders(self):
        for v in (.6, -.6, 0):
            u = Train(v, hold=(2, .5))
            gates, points = experiment(u)
            state = local(gates)
            self.assertEqual(state["display"], u.compare())
            self.assertEqual(state["r:write"], state["r:receive"])
            self.assertEqual(state["f:write"], state["f:receive"])
            for w in (-.8, 0, .8):
                self.assertEqual(state, serial(gates, laws(points, w)))
            report = contrast(u)
            self.assertGreater(report["extensions"], 1)
            self.assertGreater(report["diamonds"], 0)
            self.assertEqual(report["flags"], [])

    def test_dependencies(self):
        one = Gate((), lambda: 1)
        graph = {"a": one, "b": one, "c": Gate(("a", "b"), lambda a, b: a+b)}
        self.assertEqual(audit(graph)["extensions"], 2)
        self.assertEqual(audit(graph)["diamonds"], 1)
        self.assertRaises(ValueError, serial, graph, ["c", "a", "b"])
        self.assertRaises(ValueError, serial, graph, ["a", "a", "b", "c"])
        self.assertRaises(ValueError, serial, graph, ["a", "b"])
        self.assertRaises(ValueError, local, {"a": Gate(("a",), lambda x: x)})
        self.assertRaises(ValueError, audit, graph, {"a": {"c"}})

    def test_marker(self):
        report = contrast(Train())
        self.assertEqual(set(report["marked"]), {"r:hit", "f:hit"})
        self.assertTrue(report["equivalent_without_return"])
        self.assertFalse(report["equivalent_with_return"])
        self.assertEqual(len(report["witness"]), 2)

    def test_partition(self):
        p, q = [probe(k) for k in (False, True)]
        self.assertEqual(p["classes"], 1)
        self.assertGreater(q["classes"], 1)
        self.assertRaises(ValueError, partition, {0: 0}, {"x": {0: 1}})
