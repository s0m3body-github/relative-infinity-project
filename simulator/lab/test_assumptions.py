"""Tests for physical dependencies, controlled substitutions and evidence strength."""
from copy import deepcopy
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch

from .catalogue import definitions, load
from .experiments import replay
from .index import plan
from .interventions import equivalences, intervene, same_inputs
from .validation import register_index


class AssumptionTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.lab = load()

    def test_scientifically_pending_even_at_both_ends_of_an_import(self):
        edges = {"a.py": {"test_a.py"}}
        with patch("simulator.lab.index.python_index", return_value=(edges, set())), \
                patch("simulator.lab.index.queue_index", return_value=({}, {})):
            result = plan(self.lab, ["a.py", "test_a.py", "unseen", "second-width.v1"])
        self.assertEqual(result["software_mapped"], ["a.py", "test_a.py"])
        self.assertEqual(result["scientifically_mapped"], ["second-width.v1"])
        self.assertEqual(result["awaiting_scientific_classification"], ["a.py", "test_a.py", "unseen"])
        self.assertEqual(result["unmapped"], ["unseen"])
        self.assertEqual(set(result["scientific"]["measurements"]),
                         {"helium-ion-extra-width", "hydrogen-extra-width"})

    def test_a_new_version_cannot_change_an_old_name(self):
        with TemporaryDirectory() as root:
            specs = Path(root)
            for v in ("1", "2"):
                (specs/f"assumptions.v{v}.json").write_text('{"term":["law","version '+v+'"]}')
            terms = definitions(specs)
            self.assertEqual(terms["term.v1"][1], "version 1")
            self.assertEqual(terms["term.v2"][1], "version 2")
            (specs/"assumptions.v3.json").write_text('{"term.v1":["law","rebind"]}')
            with self.assertRaises(ValueError):
                definitions(specs)
        self.assertEqual(self.lab.impact(["scalar-pole"]), self.lab.impact(["scalar-pole.v1"]))
        self.assertEqual(self.lab.impact(["scalar-pole.v2"])["unmapped"], ["scalar-pole.v2"])

    def test_matrix_has_reasons_and_exact_priority_membership(self):
        rows = register_index()
        self.assertEqual(len(rows), 261)
        for prep in ("ideal", "stage-survival"):
            gaps = {k for k, v in rows.items() if v["preparations"][prep]["reference_verdict"] == "PASS"
                    and v["preparations"][prep]["hajduch_verdict"] == "GAP"}
            self.assertEqual(len(gaps), 33)
            self.assertEqual(gaps, {k for k, v in rows.items() if v["challenge"]})
        for row in rows.values():
            self.assertTrue(row["physical_assumptions"])
            for name, why in row["physical_assumptions"].items():
                self.assertIn(name, self.lab.assumptions)
                self.assertTrue(why.strip())

    def test_controlled_removal_preserves_observations_and_adverse_baseline(self):
        result = intervene(self.lab, "second-width")
        self.assertFalse(result["credit"])
        self.assertFalse(result["unimplemented"])
        self.assertEqual(len(result["comparisons"]), 4)
        for row in result["comparisons"]:
            self.assertEqual((row["before"], row["after"]), ("GAP", "PASS"))
            self.assertEqual(row["evidence_mode"], "fresh_calculation")
            for point in row["points"]:
                self.assertAlmostEqual(point["after"], 2*point["before"])
                self.assertGreaterEqual(point["margin_after"], 0)
                bad = dict(point, observed=point["observed"]+1)
                with self.assertRaises(ValueError):
                    same_inputs(point, bad)

    def test_replacement_retains_both_margins_and_exposes_a_new_record(self):
        result = intervene(self.lab, "boost-vertex", "uniform-lab")
        self.assertEqual(len(result["comparisons"]), 5)
        self.assertFalse(result["unimplemented"])
        for row in result["comparisons"]:
            self.assertEqual(row["before"]["verdict"], row["after"]["verdict"])
            self.assertAlmostEqual(row["before"]["linear_margin"], row["after"]["linear_margin"])
        self.assertGreater(result["directions"]["hydrogen"]["separation"], .35)
        self.assertEqual(result["directions"]["rest"]["separation"], 0)
        self.assertTrue(any(r["after"]["verdict"] == "GAP"
                            for r in intervene(self.lab, "boost-vertex", "lab-vertex")["comparisons"]))
        self.assertFalse(result["credit"])
        self.assertEqual(len(equivalences(self.lab)), 6)

    def test_either_sign_with_or_without_the_second_pole(self):
        result = intervene(self.lab, "minimal-scalar-stress.v4", "improved-scalar-stress.v4")
        self.assertFalse(result["credit"])
        self.assertFalse(result["unimplemented"])
        a, b = result["comparisons"]
        self.assertIsNone(a["extra"])
        self.assertLess(b["extra"], 0)
        for item in (a, b):
            self.assertLess(item["before"], 0)
            self.assertGreater(item["after"], 0)

    def test_ruler_changes_with_fixed_load(self):
        trial = intervene(self.lab, "radial-inverse.v3", "radial-harmonic.v3")
        self.assertFalse(trial["credit"])
        self.assertFalse(trial["unimplemented"])
        self.assertEqual(len(trial["comparisons"]), 9)
        first = trial["comparisons"][0]
        self.assertEqual(first["evidence_mode"], "archive_verification")
        self.assertEqual(first["clock"], "one")
        self.assertGreater(first["before"]["contrast"], .00017)
        self.assertLess(abs(first["after"]["contrast"]), 1e-12)
        self.assertLess(first["after"]["double"], 0)
        self.assertEqual(trial["impact"]["experiments"], ["radial-exterior.v1"])

    def test_radial_verifier_rejects_moved_stations_and_edited_signals(self):
        for path in (("station-one-harmonic", "cases", 3, "stations", 0, "r"),
                     ("station-limit-inverse", "cases", 3, "contrast"),
                     ("ray-two-inverse", "angles", 0, 4),
                     ("ray-one-inverse", "travel", 2, "time"),
                     ("station-one-harmonic", "work", "double")):
            data = deepcopy(self.lab.studies["radial-exterior.v1"].record)
            node = data["results"]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] += .001
            from .radial import verify
            with self.assertRaises(ValueError, msg=str(path)):
                verify(data)

    def test_fixed_conversion_only_changes_the_environmental_response(self):
        trial = intervene(self.lab, "scale-conversion.v2", "fixed-conversion.v2")
        self.assertFalse(trial["credit"])
        # A held neutral source does not supply the old paired conversion intervention.
        self.assertEqual(trial["unimplemented"], ["bound-receiver.v1", "bound-refine.v1"])
        self.assertEqual(len(trial["comparisons"]), 3)
        for item in trial["comparisons"]:
            self.assertLess(item["after"]["clock"], -.9999)
            self.assertGreater(item["before"]["clock"], .9999)
        lab = deepcopy(self.lab)
        lab.studies["bound-fall.v1"].record["results"]["hold-3-0"]["levels"][0][0] += .001
        with self.assertRaises(ValueError):
            intervene(lab, "scale-conversion.v2", "fixed-conversion.v2")
        for key in ("inertia", "gradient"):
            altered = deepcopy(self.lab)
            row = altered.studies["bound-fall.v1"].record["results"]["ramp-4-0-128-512"]
            if key == "inertia":
                row[key][0][0] *= 1.00002
            else:
                row[key] *= 1.000000001
            with self.assertRaises(ValueError):
                intervene(altered, "scale-conversion.v2", "fixed-conversion.v2")

    def test_composition_bound_rejects_an_incorrect_bracket(self):
        from .bound import composition
        rows = self.lab.studies["bound-source.v1"].record["results"]
        masses = rows["scan-2"]["masses"]
        self.assertLess(max(composition(masses)), 846000)
        with self.assertRaises(ValueError):
            composition(masses[::-1])

    def test_nonexecutable_removal_is_reported_as_open(self):
        report = intervene(self.lab, "scalar-pole")
        self.assertIn("emitter-metric.v1", report["unimplemented"])
        self.assertEqual(report["comparisons"], [])
        self.assertFalse(report["credit"])
        with self.assertRaises(ValueError):
            intervene(self.lab, "scalar-pole.v99")

    def test_signed_metric_reconstruction_is_archive_only(self):
        metric = replay(self.lab, "emitter-metric.v1")
        self.assertEqual(metric["doublets"], 147)
        self.assertEqual(metric["evidence_mode"], "archive_verification")
        self.assertEqual(replay(self.lab, "emitter-angle.v1")["evidence_mode"], "fresh_calculation")
        lab = deepcopy(self.lab)
        sample = lab.studies["emitter-metric.v1"].record["results"]["strain-null-48-128"]["samples"][0]
        sample["even"], sample["odd"] = sample["odd"], sample["even"]
        with self.assertRaises(ValueError):
            replay(lab, "emitter-metric.v1")
