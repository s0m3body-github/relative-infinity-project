"""Check the replacement dispatch independently from the pinned positional runner."""
from importlib import import_module
import unittest
from unittest.mock import patch

from .providers import Registry, routes
from .validation import historical


class DispatchTest(unittest.TestCase):
    def test_exact_coverage(self):
        for prep in ("ideal", "stage-survival"):
            cases = [r["case"] for r in historical(prep)]
            self.assertEqual(list(routes(prep)), cases)
        with self.assertRaises(ValueError):
            routes("other")

    def test_late_import_by_name_and_output_identity(self):
        with patch("simulator.lab.providers.import_module", wraps=import_module) as load:
            table = routes("ideal")
            load.assert_not_called()
            result = table["swap-revival"].evaluate()
            load.assert_called_once_with("simulator.evidence")
            self.assertEqual(result["case"], "swap-revival")
        with patch("simulator.lab.providers.import_module") as load:
            load.return_value.swap_revival.return_value = {"case": "different"}
            with self.assertRaises(ValueError):
                table["swap-revival"].evaluate()

    def test_registration_collision_and_preparation(self):
        case = Registry().provider("simulator.examples")
        case("raised-clock", "raised_clock")
        with self.assertRaises(ValueError):
            case("raised-clock", "raised_clock")
        for prep in ("ideal", "stage-survival"):
            self.assertEqual(routes(prep)["two-photon-yield"].args, (prep == "stage-survival",))
