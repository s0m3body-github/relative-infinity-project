import copy
import unittest
from unittest.mock import patch

from simulator import parity
from simulator.evidence import evaluate


class ReferenceParity(unittest.TestCase):
    def test_argon_replay_keeps_the_old_failure_and_requires_identical_observations(self):
        old, = evaluate(case="hydrogenic-2s-ion-lifetimes")
        new, = evaluate(case="hydrogenic-current-ion-lifetimes")
        old_key, new_key = [(r["case"], "case", "") for r in (old, new)]
        enrolled = {old_key: "GAP", new_key: "PASS"}
        hashes = {r["case"]: parity.fingerprint(r) for r in (old, new)}
        with patch.object(parity, "baseline", return_value=(enrolled, hashes)):
            gate = parity.assess([old, new], "ideal")
            self.assertEqual(gate["numerical_gate"], "covered")
            self.assertEqual({t["status"] for t in gate["targets"]}, {"pass", "replayed"})
            self.assertEqual(old["status"], "GAP")
            changed = copy.deepcopy(new)
            changed["comparison"]["points"][-1]["observed_se"] *= 2
            self.assertFalse(parity.same_measurement(old, changed))
            self.assertEqual(parity.assess([old, changed], "ideal")["open_targets"], 2)
            self.assertEqual(parity.assess([old], "ideal")["open_targets"], 2)
            overwritten = copy.deepcopy(old)
            overwritten["status"] = "PASS"
            self.assertEqual(parity.assess([overwritten, new], "ideal")["open_targets"], 1)
            for field in ("status", "reference"):
                lost = copy.deepcopy(new)
                if field == "status":
                    lost["status"] = "GAP"
                else:
                    lost["standard"]["status"] = "GAP"
                self.assertEqual(parity.assess([old, lost], "ideal")["open_targets"], 2)

    def test_mixed_beam_and_joint_eclipse_have_their_original_scoring_units(self):
        beam, = evaluate(case="hydrogen-beam-survival")
        eclipses, = evaluate(case="j0651-eclipse-arrivals")
        scores, review = parity.collect([beam, eclipses])
        self.assertEqual(review, [])
        self.assertEqual(scores["hydrogen-beam-survival", "component", "T22 6B"], (False, False))
        accepted = [key for key, (_, s) in scores.items() if s]
        self.assertEqual(sum(scope == "component" for _, scope, _ in accepted), 14)
        self.assertEqual(sum(scope == "calibration" for _, scope, _ in accepted), 15)
        self.assertFalse(any(case == "j0651-eclipse-arrivals" for case, _, _ in accepted))

    def test_stage_survival_registers_the_wigner_readout_only_in_that_preparation(self):
        key = ("two-photon-yield", "component", "Wigner")
        for prep, accepted in (("ideal", False), ("stage-survival", True)):
            data = evaluate(preparation=prep, case=key[0])
            actual, _ = parity.collect(data)
            self.assertEqual(actual[key][1], accepted)
            expected, _ = parity.baseline(prep)
            self.assertEqual(key in expected, accepted)

    def test_scattering_repair_uses_the_same_energy_series_in_a_joint_gap(self):
        names = ("hydrogen-impact-angle", "hydrogen-exchange-angle")
        reports = [evaluate(case=n)[0] for n in names]
        with patch.object(parity, "baseline", return_value=({}, {})):
            gate = parity.assess(reports, "ideal")
        by_energy = {t["setting"]: t["status"] for t in gate["targets"] if t["case"] == names[0]}
        self.assertEqual(by_energy, {"54 eV": "replayed", "200 eV": "replayed"})
