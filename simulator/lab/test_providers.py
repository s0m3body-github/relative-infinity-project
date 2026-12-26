"""Exercise the active measurement interface and its independent historical controls."""
from importlib import import_module
import unittest
from unittest.mock import patch

from .providers import Registry, routes
from .catalogue import ROOT, SPECS, read
from .validation import compare_reports, historical


class DispatchTest(unittest.TestCase):
    def test_simulator_uses_only_the_requested_provider(self):
        from simulator.evidence import evaluate

        with patch("simulator.lab.providers.Route.evaluate", autospec=True,
                   side_effect=lambda route: route.args) as run:
            self.assertEqual(evaluate("stage-survival", "two-photon-yield"), [(True,)])
            run.assert_called_once()
            self.assertEqual(run.call_args.args[0].case, "two-photon-yield")
            with self.assertRaises(ValueError):
                evaluate("ideal", "missing")
            with self.assertRaises(ValueError):
                evaluate("bad-preparation", "swap-revival")
            run.assert_called_once()

    def test_archive_variants_cannot_hide_a_changed_report(self):
        spec = read(SPECS/"register.json")
        variants = read(ROOT/spec["case_reports"])
        for prep in spec["preparations"]:
            runs = [v for v in variants.values() if v["preparation"] == prep]
            outcomes = [compare_reports(prep, v["reports"], v["digests"]) for v in runs]
            self.assertCountEqual([v["matched_case_digests"] for v in outcomes], [261, 258])
            self.assertCountEqual([v["same_report"] for v in outcomes], [True, False])
            reference = runs[0]
            with self.assertRaises(ValueError):
                compare_reports(prep, reference["reports"], runs[1]["digests"])
            with self.assertRaises(ValueError):
                compare_reports(prep, "0"*64, reference["digests"])
            with self.assertRaises(ValueError):
                compare_reports(prep, reference["reports"], {})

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
