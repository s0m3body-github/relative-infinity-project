"""Adverse controls for the experiment boundary, independent of scheduler availability."""
from copy import deepcopy
from pathlib import Path
import tempfile
import unittest
from zipfile import ZipFile

from .catalogue import ROOT, load, verify_pin, verify_sources, ordered
from .experiments import replay
from .binding import stability, splitting
from .validation import check_register, register_index
from .policy import check_imports


class EvidenceTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.catalogue = load()

    def test_changed_evidence_and_uncontained_paths_rejected(self):
        with tempfile.TemporaryDirectory() as folder:
            root = Path(folder)
            (root/"result").write_bytes(b"edited")
            with self.assertRaises(ValueError):
                verify_pin(root, "result", "0"*64)
            with self.assertRaises(ValueError):
                verify_pin(root, "../result", "0"*64)

    def test_retired_source_is_data_and_cannot_replace_an_input_or_change_its_hash(self):
        study = self.catalogue.studies["mirror-hoi.v1"]
        pins = study.record["sources"]
        self.assertIn("simulator/lab/issued/mirror-hoi.v1.zip", study.paths)
        with tempfile.TemporaryDirectory() as folder:
            path = Path(folder)/"archive.zip"
            name = "simulator/test_hoi.py"
            entry = {name: pins[name]}
            with ZipFile(path, "w") as archive, ZipFile(ROOT/"simulator/lab/issued/mirror-hoi.v1.zip") as original:
                archive.writestr("simulator/", b"")
                archive.writestr(name, original.read(name))
            self.assertEqual(verify_sources(ROOT, entry, path), {name})
            with self.assertRaises(ValueError):
                verify_sources(ROOT, entry, path, required={name})
            for name in ("simulator/evidence.py", study.spec["protocol"], "unknown.py"):
                with ZipFile(path, "w") as archive:
                    archive.writestr(name, b"changed")
                with self.assertRaises(ValueError):
                    verify_sources(ROOT, pins, path)

    def test_theory_and_solver_cannot_import_fixtures_or_queue(self):
        for source in ("from .experiments import replay", "import rip_queue",
                       "from simulator import evidence", "from pathlib import Path"):
            with self.assertRaises(ValueError):
                check_imports("models", source)
        check_imports("models", "from math import sqrt")

    def test_impact_follows_hypothesis_and_publication(self):
        affected = self.catalogue.impact(["scalar-pole"])
        self.assertEqual(set(affected["experiments"]),
                         {"emitter-transport.v1", "emitter-stability.v1", "emitter-frame.v1",
                          "emitter-stress.v1", "emitter-splitting.v1", "emitter-interval.v1",
                          "emitter-metric.v1", "emitter-pitch.v1", "bound-beat.v1",
                          "bound-fall.v1", "bound-source.v1", "bound-interval.v1",
                          "transverse-stress.v1", "bound-receiver.v1", "bound-refine.v1",
                          "maxwell-clock.v1", "maxwell-pitch.v1", "bound-dressing.v1",
                          "bound-components.v1", "interval-readout.v1", "interval-switch.v1",
                          "internal-transfer.v1", "scale-medium.v1", "scale-direction.v1", "scale-doublet.v1",
                          "scale-odd.v1", "scale-plane.v1", "scale-arrival.v1", "scale-wait.v1",
                          "scale-cavity.v1", "scale-recoil.v1", "scale-flow.v1", "scale-fringe.v1",
                          "scale-resolution.v1", "scale-chain.v1", "scale-pump.v1", "scale-uniform.v1",
                          "scale-uniform.v2", "scale-copies.v1", "scale-transfer.v1", "scale-transfer.v2"})
        targets = self.catalogue.impact(["conformal-source"])["experiments"]
        self.assertCountEqual(targets,
                              ["emitter-stress.v1", "emitter-splitting.v1", "emitter-interval.v1",
                               "emitter-metric.v1", "emitter-pitch.v1", "bound-interval.v1",
                               "maxwell-clock.v1", "maxwell-pitch.v1", "bound-components.v1",
                               "interval-readout.v1", "interval-switch.v1"])
        for name in targets:
            for parent in self.catalogue.studies[name].spec["requires"]:
                if parent in targets:
                    self.assertLess(targets.index(parent), targets.index(name))
        self.assertTrue(any(p.endswith("transport/README.md") for p in affected["publications"]))
        path = "quantum/electron_current/radiation/moving/bismuth.json"
        self.assertEqual(self.catalogue.impact([path])["experiments"],
                         ["emitter-ring.v1", "emitter-angle.v1"])
        self.assertEqual(self.catalogue.impact(["missing"])["unmapped"], ["missing"])
        with self.assertRaises(ValueError):
            ordered({"a": ["b"], "b": ["a"]})
        with self.assertRaises(ValueError):
            ordered({"a": ["missing"]})

    def test_chain_and_copy_controls(self):
        lab = self.catalogue
        self.assertGreater(replay(lab, "scale-uniform.v1")["residual"], 1e-5)
        self.assertLess(replay(lab, "scale-uniform.v2")["residual"], 1e-8)
        self.assertGreater(replay(lab, "scale-transfer.v1")["common"], .01)
        self.assertLess(replay(lab, "scale-transfer.v2")["common"], 1e-5)
        for name, path in (
                ("scale-chain.v1", ("local-shared-1-32", "results", "uniform", "exterior")),
                ("scale-pump.v1", ("local-shared-1-layer-16-32", "returned")),
                ("scale-uniform.v1", ("internal-free-0-8", "unsupported")),
                ("scale-uniform.v2", ("internal-free-0-8", "profile", 1)),
                ("scale-copies.v1", ("local-2-1536", "controls", "sudden", "records", "joint", "2", 1, 1)),
                ("scale-copies.v1", ("local-2-1536", "cases", "local-shared-1-prepared-32",
                                     "relative", "dark", "111", "excitation")),
                ("scale-transfer.v1", ("transfer-local-shared-1-32-1536", "source", "setting", "force")),
                ("scale-transfer.v2", ("transfer-internal-shared-1-16-1536", "source", "setting", "steps")),
                ("scale-transfer.v2", ("transfer-internal-free-0-16-1152", "readings", 2, "mechanical",
                                       "mean", 0))):
            node = lab.studies[name].record["results"]
            for key in path[:-1]:
                node = node[key]
            old = node[path[-1]]
            try:
                node[path[-1]] = old*(1+1e-10) if path[-1] == "force" else old+1
                with self.assertRaises(ValueError, msg=str(path)):
                    replay(lab, name)
            finally:
                node[path[-1]] = old

    def test_cavity_and_receiver(self):
        lab = self.catalogue
        self.assertGreater(replay(lab, "scale-cavity.v1")["floor"], 0.)
        self.assertLess(replay(lab, "scale-recoil.v1")["leak"], .001)
        self.assertGreater(replay(lab, "scale-flow.v1")["inertia"], 1.)
        self.assertLess(replay(lab, "scale-fringe.v1")["matched"], 1e-5)
        measured = replay(lab, "scale-resolution.v1")["observed"]
        self.assertGreater(measured[0], .01)
        self.assertLess(measured[1], -.01)
        for name, path in (
                ("scale-cavity", ("internal-free-0-8-96", "radiation", "double", "channels", 0, "second")),
                ("scale-recoil", ("local-free-1-oneway-32", "ledger", 1, "missing")),
                ("scale-recoil", ("local-free-1-kick-32", "windows", 0, "readings", 0, "beat", 2)),
                ("scale-flow", ("internal-shared-1-8-96", "trials", 2, "energy_wave")),
                ("scale-fringe", ("local-shared-0-kick-1-fine", "fields", 0, "results", "8",
                                  "records", "ordinary", "47", 1, 0))):
            trial = lab.studies[name+".v1"].record["results"][path[0]]
            node = trial
            for key in path[1:-1]:
                node = node[key]
            old = node[path[-1]]
            try:
                node[path[-1]] = old+1
                with self.assertRaises(ValueError, msg=str(path)):
                    replay(lab, name+".v1")
            finally:
                node[path[-1]] = old

    def test_propagation_and_clock(self):
        lab = self.catalogue
        self.assertLess(replay(lab, "scale-odd.v1")["near"], .01)
        self.assertLess(replay(lab, "scale-plane.v1")["broken"], -4.)
        self.assertGreater(replay(lab, "scale-arrival.v1")["fast"], 10.)
        self.assertEqual(replay(lab, "scale-wait.v1")["free"], 1085)
        for name, path in (
                ("scale-odd", ("internal-3-base-fine", "results", "30-8", "coefficients", 2, 1, 2)),
                ("scale-plane", ("mixed-0-32", "outputs", 0, "old")),
                ("scale-arrival", ("local-free-128-0-768", "windows", "late", "pairs", 0,
                                   "pulses", 1, "bit", 0)),
                ("scale-wait", ("local-free-1-32", "pairs", 2, "series", 188)),
                ("scale-wait", ("internal-shared-0-32", "pairs", 0, "costs", "1000", "necessary"))):
            spoiled = deepcopy(lab)
            node = spoiled.studies[name+".v1"].record["results"]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] += 1
            with self.assertRaises(ValueError, msg=str(path)):
                replay(spoiled, name+".v1")

    def test_scale_experiments(self):
        lab = self.catalogue
        self.assertLess(replay(lab, "internal-transfer.v1")["forward"][0], -16.)
        self.assertEqual(replay(lab, "scale-medium.v1")["spectra"], 30)
        self.assertEqual(replay(lab, "scale-direction.v1")["pairs"], 1728)
        self.assertLess(replay(lab, "scale-doublet.v1")["shared"], 1e-6)
        for name, path in (
                ("internal-transfer", ("rest-3-fine", "charges", 0, 0)),
                ("scale-medium", ("internal-1-cut", "nullity")),
                ("scale-medium", ("local-3-source2", "cases", 1, "samples", 0, 3)),
                ("scale-direction", ("1-2", "values", 0, 2)),
                ("scale-direction", ("optical", "observations", 0, "rows", 2, "residual")),
                ("scale-doublet", ("internal-3-base-fine", "variants", "both", "samples",
                                   "30-8", "energy", 2, 1))):
            spoiled = deepcopy(lab)
            node = spoiled.studies[name+".v1"].record["results"]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] += 1
            with self.assertRaises(ValueError, msg=str(path)):
                replay(spoiled, name+".v1")

    def test_contact_and_switch(self):
        lab = self.catalogue
        self.assertGreater(replay(lab, "bound-dressing.v1")["free"], .019)
        self.assertLess(replay(lab, "bound-components.v1")["frozen"], -1.)
        self.assertEqual(replay(lab, "interval-readout.v1")["misses"], 120)
        self.assertEqual(replay(lab, "interval-switch.v1")["samples"], 120)
        for name, path in (("bound-dressing", ("cert-free", "weights", 1)),
                           ("bound-dressing", ("mid-2", "groups", "induced", "field", 2, 0)),
                           ("bound-components", ("strain-mid-144-99", "samples", 4, "odd")),
                           ("interval-readout", ("half-left-96-4", "observations", 2,
                                                 "records", 0, 0, 1)),
                           ("interval-switch", ("lapse-mid-96-4", "cosine", 3, "bound"))):
            copy = deepcopy(lab)
            node = copy.studies[name+".v1"].record["results"]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] = "1000" if isinstance(node[path[-1]], str) else node[path[-1]]+1
            with self.assertRaises(ValueError, msg=str(path)):
                replay(copy, name+".v1")

    def test_maxwell_projections_and_clock_signs(self):
        trial = replay(self.catalogue, "maxwell-clock.v1")
        self.assertEqual(trial["points"], 91)
        self.assertAlmostEqual(trial["zero"], .060329374990165, places=13)
        self.assertLess(trial["miss"], -.01)
        refined = replay(self.catalogue, "maxwell-pitch.v1")
        self.assertLess(refined["worst"], .01)
        self.assertLess(refined["derivative"], .0001)
        for study, path in (("clock", ("field-2-384", "points", 11, "reading", "crossT")),
                            ("clock", ("field-5-384", "points", 1, "reference", "printedPhoton")),
                            ("clock", ("continuum", "bracket", "hi")),
                            ("clock", ("left-96-4-99", "samples", 4, "odd")),
                            ("pitch", ("mid-144-101", "samples", 1, "even")),
                            ("pitch", ("right", "grids", "1536-4", "probes", 0, "half"))):
            lab = deepcopy(self.catalogue)
            name = "maxwell-"+study+".v1"
            node = lab.studies[name].record["results"]
            for k in path[:-1]:
                node = node[k]
            node[path[-1]] += 1
            with self.assertRaises(ValueError, msg=str(path)):
                replay(lab, name)

    def test_transverse_control_preserves_the_failed_expression(self):
        trial = replay(self.catalogue, "transverse-stress.v1")
        self.assertEqual(trial["evidence_mode"], "archive_verification")
        self.assertLess(trial["printed"], -89)
        self.assertGreater(trial["trace"], 2.6)
        for path in (("pair-5-24-256", "points", 1, "printed"),
                     ("pair-2-36-256", "field"),
                     ("check-1-36-256", "points", 2, "analytic"),
                     ("reference", "branches", 1, "extra"),
                     ("pressure-minimal-1-192", "disks", 1, "integral"),
                     ("tensor-3-32", "raw", "yy")):
            data = deepcopy(self.catalogue.studies["transverse-stress.v1"].record)
            node = data["results"]
            for key in path[:-1]:
                node = node[key]
            node[path[-1]] += .1
            from .transverse import verify
            with self.assertRaises(ValueError, msg=str(path)):
                verify(data)

    def test_failed_controls_are_mandatory(self):
        study = self.catalogue.studies["emitter-stability.v1"]
        data = deepcopy(study.record)
        self.assertEqual(stability(data)["filter"], "GAP")
        data["results"]["charge"]["fine"]["tests"]["filter"]["error"] = 0
        with self.assertRaises(ValueError):
            stability(data)

    def test_two_methods_and_archived_decisions(self):
        report = replay(self.catalogue, "emitter-ring.v1")
        self.assertEqual(len(report["rows"]), 3)
        self.assertEqual(report["rows"][0]["models"]["laboratory"]["verdict"], "GAP")
        self.assertFalse(report["comparison"]["eligible_for_review"])
        self.assertIn("energy", report["comparison"]["unpriced"])
        self.assertEqual(replay(self.catalogue, "emitter-frame.v1")["withheld"], 5)

    def test_signed_splitting_and_failed_volume_check_survive(self):
        study = self.catalogue.studies["emitter-splitting.v1"]
        record = deepcopy(study.record)
        self.assertEqual(splitting(record)["doublets"], 504)
        row = record["results"]["bare-high-48-128"]["samples"][0]
        row["even"], row["odd"] = row["odd"], row["even"]
        with self.assertRaises(ValueError):
            splitting(record)
        record = deepcopy(study.record)
        record["audit"]["flags"] = []
        with self.assertRaises(ValueError):
            splitting(record)
        later = replay(self.catalogue, "emitter-interval.v1")
        self.assertGreater(later["original"], 2e-6)
        self.assertLess(later["box"], 1e-8)
        self.assertEqual(later["misses"], ["bare", "half"])
        self.assertEqual(replay(self.catalogue, "emitter-pitch.v1")["comparisons"], 8)

    def test_bound_clock_controls(self):
        lab = deepcopy(self.catalogue)
        self.assertCountEqual(lab.impact(["exchange-doublet.v2"])["experiments"],
                              ["bound-beat.v1", "bound-fall.v1", "bound-interval.v1",
                               "bound-source.v1", "bound-receiver.v1", "bound-refine.v1",
                               "maxwell-clock.v1", "maxwell-pitch.v1", "bound-dressing.v1",
                               "bound-components.v1", "interval-readout.v1", "interval-switch.v1",
                               "internal-transfer.v1", "scale-medium.v1", "scale-direction.v1",
                               "scale-doublet.v1", "scale-odd.v1", "scale-plane.v1",
                               "scale-arrival.v1", "scale-wait.v1", "scale-cavity.v1",
                               "scale-recoil.v1", "scale-flow.v1", "scale-fringe.v1", "scale-resolution.v1",
                               "scale-chain.v1", "scale-pump.v1", "scale-uniform.v1", "scale-uniform.v2",
                               "scale-copies.v1", "scale-transfer.v1", "scale-transfer.v2"])
        self.assertEqual(lab.impact(["local-branch.v2"])["experiments"], ["bound-fall.v1"])
        self.assertEqual(replay(lab, "bound-interval.v1")["doublets"], 126)
        self.assertLess(replay(lab, "bound-source.v1")["composition_ceiling"], 1.)
        for area, trial, key, change in (
                ("beat", "read-128-2-identity", "trials", lambda x: x["coherent"]["stored"].pop()),
                ("fall", "ramp-4-0-128-512", "samples", lambda x: x.reverse()),
                ("interval", "strain-48-128-99", "samples", lambda x: x.reverse()),
                ("source", "scan-2", "tuned", lambda x: x.update(spread=0.))):
            name = "bound-"+area+".v1"
            self.assertEqual(replay(lab, name)["evidence_mode"], "archive_verification")
            change(lab.studies[name].record["results"][trial][key])
            with self.assertRaises(ValueError):
                replay(lab, name)

    def test_neutral_source_receiver_and_adverse_edits(self):
        lab = self.catalogue
        first = replay(lab, "bound-receiver.v1")
        self.assertEqual(len(first["misses"]), 9)
        self.assertAlmostEqual(first["observed"]["tuned35"], -35.30531, delta=.0001)
        refined = replay(lab, "bound-refine.v1")
        self.assertAlmostEqual(refined["crossings"][0], 18.941414, delta=.00001)
        for area, path in (
                ("receiver", ("source2", "U", 1, 0)),
                ("receiver", ("quadrature", "programs", 1, "weights", 1)),
                ("receiver", ("tuned20-long2", "trials", 1, "records", 0, 0, 1)),
                ("receiver", ("forward35-short1", "trials", 1, "audit", "balance")),
                ("refine", ("held-2560-0.5", "matches", 0, "shifts", 1, 0)),
                ("refine", ("held-1280-1", "observations", 0, 1, "measured", 1, 1, 0)),
                ("refine", ("scale80-large", "trials", 2, "masses", 0))):
            name = "bound-"+area+".v1"
            altered = deepcopy(lab)
            node = altered.studies[name].record["results"]
            for entry in path[:-1]:
                node = node[entry]
            node[path[-1]] += .001
            with self.assertRaises(ValueError, msg=str(path)):
                replay(altered, name)

    def test_equal_totals_do_not_justify_changed_individual_outcomes(self):
        import csv
        with (ROOT/"simulator/measurement-results.csv").open(newline="") as stream:
            readings = [dict(case=r["case"], reference=r["reference_verdict"],
                             candidate=r["hajduch_verdict"], counts=int(r["records"]),
                             criterion=r["criterion"], source=r["source"])
                        for r in csv.DictReader(stream) if r["preparation"] == "ideal"]
        index = register_index()
        for r in readings:
            r["source"] = index[r["case"]]["preparations"]["ideal"]["report_source"]
        self.assertEqual(check_register("ideal", readings)["cases"], 261)
        i = next(i for i, row in enumerate(readings) if row["candidate"] == "GAP")
        readings[0]["candidate"], readings[i]["candidate"] = "GAP", "PASS"
        with self.assertRaises(ValueError):
            check_register("ideal", readings)
        with self.assertRaises(ValueError):
            check_register("ideal", readings[1:] + readings[1:2])

    def test_explicit_and_unmapped_historical_dependencies_stay_distinct(self):
        cases = register_index()
        self.assertIn("gravimeters", cases["madison-strontium-clock-gradient"]["dependencies"])
        self.assertIsNone(cases["swap-revival"]["dependencies"])
        self.assertEqual(len(cases["swap-revival"]["preparations"]), 2)

    def test_csv_locator_and_report_caption_are_separately_fixed(self):
        case = register_index()["act-electron-field-lensing"]["preparations"]["ideal"]
        self.assertIn("lambda.gsfc.nasa.gov", case["source"])
        self.assertTrue(case["report_source"].startswith("ACT DR6 v1.2"))

    def test_reference_and_supplement_are_scored_independently(self):
        scores = replay(self.catalogue, "mirror-hoi.v1")["decisions"]
        self.assertEqual(scores["hoi-coherent-power"], ["GAP", "PASS"])
        self.assertEqual(scores["hoi-photon-correlations"], ["GAP", "GAP"])
