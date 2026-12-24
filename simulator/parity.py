"""First-priority measurements and regression controls across the registered cases."""

import csv
import hashlib
import json
from math import isclose
from pathlib import Path

from synthesis.counterexamples.components import decisions
from quantum.electron_current.collision_light.response.prompt_light import adjudication

HERE = Path(__file__).resolve().parents[1] / "synthesis/counterexamples"
PREPARATIONS = ("ideal", "stage-survival")
BEAM_CASES = {"hydrogen-beam-survival", "hydrogen-plaquette-beam"}
# Same 15 counting intervals and two speed calibrations as the archived 187-case run.
BEAM_CONTROL_DIGEST = "b61c4707d1785bf23c70ef0b993275a5c784e78a96f373eb49e171d0d45c28cf"

# Reviewed pairs use the same measured endpoint, primary reference prediction,
# calibration and acceptance test. Alternative mechanisms retain their own case.
REPLAYS = {
    "hydrogen-contact-return-50ev": "hydrogen-per-encounter-50ev",
    "hydrogen-optical-2p-scale": "hydrogen-pair-optical-scale",
    "hydrogenic-2s-ion-lifetimes": "hydrogenic-current-ion-lifetimes",
    "hydrogen-extra-width": "hydrogen-plaquette-lifetime",
    "helium-ion-extra-width": "helium-plaquette-lifetime",
    "lunar-rigid-rotation": "lunar-combined-rotation",
    "lunar-scalar-inertia": "lunar-log-exchange",
    "mercury-linear-clock": "mercury-range",
    "j0337-reciprocal-fall": "j0337-ratio-exchange",
    "j1738-scalar-radiation": "j1738-directional-radiation",
    "j0651-scalar-eclipse": "j0651-directional-eclipse",
    "j0348-spectrum-scalar-decay": "j0348-spectrum-decay",
    "b1913-calibrated-delay": "b1913-crossing-delay",
    "j1757-calibrated-delay": "j1757-crossing-delay",
    "j0651-material-delay": "j0651-overlap-arrivals",
    "j1539-material-surface-gravity": "j1539-junction-surface-gravity",
    "j0651-ztf-frozen-delay": "j0651-quarter-stellar-clock",
}
COMPONENT_REPLAYS = {
    "hydrogen-separated-phase-16": "hydrogen-distorted-phase-16",
    "hydrogen-contact-return-50ev": "hydrogen-per-encounter-50ev",
    "hydrogen-material-s-over-p": "hydrogen-material-mixed-s-over-p",
    "hydrogen-impact-angle": "hydrogen-exchange-angle",
    "hydrogen-elastic-flux": "hydrogen-target-elastic-flux",
    "hydrogen-calibrated-excitation-angle": "hydrogen-charge-return-excitation",
    "hydrogen-charge-return-orbitals": "hydrogen-orbital-return-orbitals",
    "hydrogen-beam-survival": "hydrogen-plaquette-beam",
    "hydrogen-orbital-return-correlation": "hydrogen-contact-return-correlation",
}

# The reciprocal and uniform laws used the same independent 25-angle fit. The uniform law still fails.
SPECTRAL_REPLAYS = {
    "hydrogen-resolved-n3-" + law + old_suffix: "hydrogen-spectral-" + prefix + "n3-" + new_suffix
    for law, prefix in (("raw", ""), ("uniform", "contact-"), ("coulomb", "contact-"))
    for old_suffix, new_suffix in (("", "angular"), ("-total", "total"))
}
SPECTRAL_REPLAYS.update({
    "hydrogen-spectral-uniform-n3-" + panel: "hydrogen-spectral-contact-n3-" + panel
    for panel in ("angular", "total")
})
SPECTRAL_REPLAYS.update({
    case: "hydrogen-seeded-target-ratio"
    for case in ("hydrogen-impact-ratio", "hydrogen-exchange-ratio", "hydrogen-target-ratio")
})
REPLAYS.update(SPECTRAL_REPLAYS)
COMPONENT_REPLAYS.update(SPECTRAL_REPLAYS)
COMPONENT_REPLAYS["hydrogen-jpl-polarization-ccc"] = "hydrogen-jpl-polarization-seeded-ccc"



def protocol(report):
    points = report["comparison"]["points"]
    data = [report["source"], report["criterion"], report["standard"]["theory"],
            report["comparison"]["unit"], [
                [p[k] for k in ("setting", "observed", "observed_se")] +
                [p.get(k) for k in ("observed_limit", "source", "standard_source")] +
                ([p["observed_lower"], p["observed_upper"]] if report["case"] == "hydrogen-mixture-excitation" else [])
                for p in points]]
    if report["case"] == "j1539-junction-surface-gravity":
        data += [report[k] for k in ("shape", "external_allowance_fs", "initial_timing", "timing", "gravity_input_box")]
        data += [report["standard"]]
    if report["case"] == "j0651-quarter-stellar-clock":
        data += [report[k] for k in ("raw_count", "usable", "nights", "bootstrap", "sensitivity_shift",
                 "frozen_delayed_fraction", "spin_range", "original_optical_calibration", "brown_optical_calibration")]
        data += [report["standard"],report["brown_mass_junction"]["inherited_zero_spin"]["masses"]]
    if report["case"] == "j1539-keck-line-velocities":
        data += [report["calibration"], report["input_velocities"], report["shutter_audit"]["exposure_sha256"],
                 [[p[k] for k in ("observed_lower","observed_upper","acceptance_lower","acceptance_upper","standard")]
                  for p in points]]
    if report["case"].startswith("stanford-ring-"):
        data += [report["calibration"], [p["standard_band"] for p in points],
                 [[r["height_m"], r["run"], [[c, v["observed"], v["statistical_se"]]
                    for c,v in r["comparison"].items()]] for r in report["individual_runs"]]]
        if "bounded_position_control" in report:
            control = report["bounded_position_control"]
            data += [control["setting"], control["measured_interval_rad"], control["reference_interval_rad"]]
        if "common_transverse_position" in report:
            control = report["common_transverse_position"]
            data += [control["offset_interval_m"], [[r[k] for k in ("height_m", "channel", "measured_rad",
                     "statistical_se_rad", "reference_rad")] for r in control["observables"]]]
    if report["case"] == "lunar-combined-rotation":
        data += [report["calibration"], report["standard"],
                 [[p["standard"], p["hajduch"]] for p in points], report["fine"], report["refinement"]]
    if report["case"] == "lunar-log-exchange":
        data.append(report.get("binding_input"))
    if report["case"] == "stanford-path-population":
        data += [report["covariance_rad2"], [[r[k] for k in ("upper_probability", "observed_rad",
                 "statistical_se_rad", "standard_rad", "appendix2_rad")] for r in report["absolute_phases"]]]
    if "molecular_reductions" in report:
        data.append([[r[k] for k in ("calibration","energy_eV","angle_deg","observed","quoted","reference_1990")]
                     for r in report["molecular_reductions"]])
    if report["case"] == "hydrogen-seeded-target-ratio":
        data += [report["material_calibration"], report["atomic_inputs"], [p["standard"] for p in points]]
    if report["case"] == "hydrogen-jpl-polarization-seeded-ccc":
        data += [report["atomic_inputs"], report["external_training"]]
    if "excitation_calibration" in report:
        data.append(report["excitation_calibration"])
    if report["case"] in ("hydrogen-contact-return-50ev", "hydrogen-per-encounter-50ev"):
        traced = ("observed_lower", "observed_upper", "standard", "standard_trace_range")
        data.append([[p[k] for k in traced] for p in points])
    if report["case"].startswith(("hydrogen-resolved-n3-", "hydrogen-spectral-")):
        data += [report["material_calibration"], report["absolute_scale_range"],
                 [[p.get(k) for k in ("observed_lower", "observed_upper", "standard", "ccc", "wang")] for p in points]]
    if report["case"].startswith("hydrogen-spectral-"):
        data += [report["atomic_input"], report.get("external_training"), report.get("strength_input"),
                 [p.get("pecs_line_range") for p in points]]
    if report["case"].startswith("hydrogen-metastable-quench-"):
        data += [report["material_calibration"], report["quench_calibration"],
                 [[p[k] for k in ("observed_lower","observed_upper","standard","extraction","reference_extraction",
                                   "nominal_energy","horizontal_pixel_range")] for p in points]]
    if report["case"].startswith(("hydrogen-prompt-", "hydrogen-jpl-polarization-")) or report["case"] == "hydrogen-optical-2p-scale":
        data += [report["material_calibration"], report.get("detector_calibration"),
                 [[p.get(k) for k in ("acceptance_lower", "acceptance_upper", "standard", "extraction",
                                      "horizontal_pixel_range", "reference_input_range", "ccc_bracket_eV",
                                      "bracket", "polarization_energies", "prompt_polarization_range",
                                      "ccc_bracket", "ccc_endpoints", "reported_width_range")] for p in points]]
    if report["case"] == "hydrogen-metastable-quench-ccc":
        data.append([[p["ccc_bracket_eV"],p["ccc_endpoints"],p["ccc_loglog"]] for p in points])
    if report["case"].startswith("hydrogen-material-"):
        data += [report["material_calibration"], [p["standard"] for p in points]]
    if report["case"].startswith("hydrogen-pair-"):
        data += [report["material_calibration"], report["external_training"], report.get("figure_calibration"),
                 report.get("absolute_calibration"), report.get("independent_williams_test"),
                 [[p.get(k) for k in ("standard", "acceptance_lower", "acceptance_upper", "ccc_bracket_eV",
                                      "standard_trace_range", "scholz", "scholz_trace_range", "outer_bar", "inner_bar")] for p in points]]
    if report["case"] == "hydrogen-per-encounter-50ev":
        data.append(report["rotation_calibration"])
    if report["case"] in ("hydrogen-separated-phase-16", "hydrogen-distorted-phase-16"):
        data.extend([report["figure_calibration"],report["material_calibration"],report["external_training"],
            [[p[k] for k in ("acceptance_lower","acceptance_upper","standard","standard_trace_range","scholz","scholz_trace_range")] for p in points]])
    if report["case"] == "hydrogen-ionization-spin":
        data.extend([report["spin_measurements"], report["material_calibration"], report["external_training"],
                     report["detector"]])
    return data


def fingerprint(report):
    data = json.dumps(protocol(report), ensure_ascii=False, separators=(",", ":"), allow_nan=False)
    return hashlib.sha256(data.encode()).hexdigest()


def beam_control_digest(report):
    fields = ("run", "set", "positions", "delta_cm", "survival", "lower", "upper",
              "reference_log", "reference_inside", "reference_log_at_setting", "reference_inside_at_setting")
    values = [[r.get(k) for k in fields] for r in report.get("beam_controls", [])]
    return hashlib.sha256(json.dumps(values, separators=(",", ":"), allow_nan=False).encode()).hexdigest()


def same_measurement(old, new):
    if new["case"] == "hydrogen-distorted-phase-16":
        from quantum.electron_current.collision_light.response.distorted_return.measurements import same_phase_protocol
        return same_phase_protocol(old, new)
    if new["case"] == "hydrogen-per-encounter-50ev":
        from quantum.electron_current.collision_light.response.separated_pair.measurements import same_50_protocol
        return same_50_protocol(old, new)
    if new["case"] == "hydrogen-pair-optical-scale":
        from quantum.electron_current.collision_light.response.pair_contact import measurements
        return measurements.same_optical_protocol(old, new)
    pair = old["case"], new["case"]
    if pair == ("lunar-rigid-rotation", "lunar-combined-rotation"):
        from gravity.orbits.lunar_echo.attitude.rotation import calibration
        if (new.get("calibration") != calibration() or new["criterion"] != old["criterion"]
                or new["standard"] != old["standard"]):
            return False
    if new["case"] == "hydrogen-jpl-polarization-seeded-ccc":
        from quantum.electron_current.collision_light.response.spectral_target import measurements
        return measurements.same_jpl_protocol(old, new)
    if new["case"] == "hydrogen-seeded-target-ratio":
        from quantum.electron_current.collision_light.response.spectral_target import measurements
        return measurements.same_ratio_protocol(old, new)
    if new["case"].startswith("hydrogen-spectral-"):
        from quantum.electron_current.collision_light.response.spectral_target import measurements
        return measurements.same_protocol(old,new)
    if pair in (("j1539-material-surface-gravity","j1539-junction-surface-gravity"),
                ("j0651-ztf-frozen-delay","j0651-quarter-stellar-clock")):
        if old["criterion"] != new["criterion"] or old["standard"] != new["standard"]:
            return False
        if pair[0] == "j1539-material-surface-gravity":
            from gravity.compact_binary.strong_fall.moving_shell.stress.delay import hot_star as hot
            if (any(old[k] != new.get(k) for k in ("shape","external_allowance_fs"))
                or new.get("initial_timing") != {k:old["old_timing"][k] for k in ("period_s","decay","sd","reference")}
                or new.get("timing") != {"period_s":float(hot.P), "period_se_s":float(hot.DP),
                    "loss":float(hot.LOSS), "loss_se":float(hot.DLOSS), "tidal_fraction":[0.,.1]}):
                return False
        elif (any(old[k] != new.get(k) for k in ("raw_count","usable","nights","bootstrap","sensitivity_shift"))
              or new.get("frozen_delayed_fraction") != .25 or new.get("spin_range") != [0,1]
              or new.get("original_optical_calibration") != [[.26,.04],[.50,.04],[.0371,.0012],[.0142,.0010]]):
            return False
    a, b = protocol(old), protocol(new)
    if pair == ("lunar-scalar-inertia", "lunar-log-exchange"):
        from gravity.compact_binary.strong_fall.records import lunar_input
        if (a != b[:len(a)] or lunar_input() != new.get("binding_input")
                or old["later_synodic_range_check"] != new.get("later_synodic_range_check")):
            return False
    if pair == ("hydrogen-calibrated-excitation-angle", "hydrogen-charge-return-excitation"):
        if not same_hydrogen_transfer_calibration(old, new):
            return False
    elif pair == ("hydrogen-material-s-over-p", "hydrogen-material-mixed-s-over-p"):
        from quantum.electron_current.collision_light.response.material_channels import measurements
        if not measurements.same_joint_calibration(old, new):
            return False
    elif old.get("excitation_calibration") != new.get("excitation_calibration"):
        return False
    same_score = {"hydrogen-orbital-return-orbitals", "hydrogen-contact-return-correlation"}
    if new["case"] in same_score and old["criterion"] != new["criterion"]:
        return False
    # The two collision fixtures spell the same atomic cross-section unit differently.
    units = {"Bohr radius squared per steradian": "Bohr radii squared per steradian"}
    if a[0] != b[0] or units.get(a[3], a[3]) != units.get(b[3], b[3]) or a[4] != b[4]:
        return False
    for p, q in zip(old["comparison"]["points"], new["comparison"]["points"], strict=True):
        x, y = p["standard"], q["standard"]
        if x != y and (x is None or y is None or not isclose(x, y, rel_tol=1e-13, abs_tol=0)):
            return False
    if old["case"] in BEAM_CASES or new["case"] in BEAM_CASES:
        return beam_control_digest(old) == beam_control_digest(new) == BEAM_CONTROL_DIGEST
    return True


def same_hydrogen_transfer_calibration(old, new):
    # Both invert each of the same 25 measurements and take the median for a
    # single strength. The different intensity-to-strength maps are the laws on trial.
    from quantum.electron_current.collision_light.response import redistribution
    from quantum.electron_current.collision_light.response.channel_transfer import measurements
    return (old["criterion"] == new["criterion"]
            and old.get("excitation_calibration") == redistribution.training_record()
            and new.get("excitation_calibration") == measurements.training_record())


def alternate_controls(report):
    """Separately labelled controls on the same observations with external calibrations."""
    case = report["case"]
    if case == "hydrogen-ionization-spin":
        return [(p["setting"] + ", combined-field reduction at two published uncertainties",
                 abs(p["hajduch_combined_bars"])<=2, abs(p["standard_combined_bars"])<=2)
                for p in report["comparison"]["points"]]
    if case in ("hydrogen-pair-resolved-16", "hydrogen-separated-phase-16","hydrogen-distorted-phase-16"):
        rows = report["comparison"]["points"]
        controls = [("Full 16.5 eV panel at two plotted bars, Wang reference",
                     report["metrics"]["within_two"] == len(rows),
                     report["standard"]["metrics"]["within_two"] == len(rows))]
        # Retain the additional settings brought into scope by the second printed calculation.
        for p in rows:
            if abs(p["signed_standard_bars"]) > 1 and p["signed_scholz_bars"] is not None:
                controls.append((p["setting"] + ", Scholz reference at one plotted bar",
                                 abs(p["signed_hajduch_bars"]) <= 1, abs(p["signed_scholz_bars"]) <= 1))
        return controls
    if case == "hydrogen-pair-optical-scale":
        r = report["independent_williams_test"]
        return [(adjudication.WILLIAMS_SETTING,
                 *(abs(r[k]-r["observed"]) <= r["printed_two_sd"] for k in ("hajduch", "standard")))]
    if case.startswith("hydrogen-spectral-19-"):
        return [(name.upper() + " whole panel at the published normalization", report["status"] == "PASS",
                 score["within_two"] == score["total"]) for name, score in report["other_references"].items()]
    if case == "j0651-quarter-stellar-clock":
        lo, hi = report["metrics"]["observed_low"], report["metrics"]["observed_high"]
        bound = report["brown_compressed_enclosure"]
        ref = report["brown_mass_junction"]["inherited_zero_spin"]["reference"]
        # A disjoint enclosure excludes the entire fixed-quarter model. Future overlaps need a witness.
        return [("Brown two-error optical masses, frozen quarter and one stellar return",
                 False if bound[0] > hi or bound[1] < lo else None, lo <= ref <= hi)]
    if case in ("stanford-ring-narrow", "stanford-ring-bragg-narrow"):
        test = report["bounded_position_control"]
        controls = [(test["setting"], False if test["candidate_excluded"] else None, test["reference_inside"])]
        if "common_transverse_position" in report:
            survey = report["common_transverse_position"]
            controls.append(("One rear-bisector position for -0.276 cm wide and +8.95 cm upper, two statistical errors",
                             False if survey["candidate_excluded"] else None, survey["reference_inside"]))
        return controls
    if case in ("hydrogen-target-ratio", "hydrogen-seeded-target-ratio", "hydrogen-mixture-calibrated-ratio",
                "hydrogen-charge-return-ratio", "hydrogen-orbital-return-ratio", "hydrogen-contact-return-ratio"):
        rows = report["molecular_reductions"]
        controls = [(label+" molecular correction", *(all(r[key] for r in rows if r["calibration"]==label)
                 for key in ("candidate_inside","reference_inside"))) for label in ("present","lloyd","external")]
        if case == "hydrogen-mixture-calibrated-ratio":
            controls.append(("1999 calibration across one plotted bar and available flux",
                             all(r["inside_for_entire_calibration_envelope"] for r in report["calibration_envelope"]),
                             report["standard"]["status"] == "PASS"))
        if case in ("hydrogen-charge-return-ratio", "hydrogen-orbital-return-ratio", "hydrogen-contact-return-ratio"):
            controls.append(("1999 calibration across one plotted bar for the coherent return",
                             all(r["bars_inside"] for r in report["return_envelopes"]),
                             report["standard"]["status"] == "PASS"))
        return controls
    if case in BEAM_CASES:
        inside = "plaquette_inside_at_setting" if case == "hydrogen-plaquette-beam" else "extra_inside_at_setting"
        return [(r["run"] + " " + r["set"] + ", nominal accelerator energy",
                 r[inside], r["reference_inside_at_setting"])
                for r in report["beam_controls"]]
    if case == "spt-electron-scale":
        wmap = report["alternative_forecasts"]["WMAP standard"]["status"] == "PASS"
        return [("WMAP calibration", None, wmap)]
    if case in ("act-electron-field-lensing", "desi-electron-field-growth"):
        scores = report["alternative_scores"]
        cut = report["standard"]["metrics"]["chi2_limit"]
        return [("red-giant calibration", scores["red/1e-29-d16"] <= cut, scores["red/fixed"] <= cut),
                ("WMAP calibration", None, scores["wmap/fixed"] <= cut)]
    return []


def collect(reports, split_cases=()):
    all_scores, review = {}, []
    for r in reports:
        case = r["case"]
        h, s = r["status"] == "PASS", r["standard"]["status"] == "PASS"
        all_scores[case, "case", ""] = (h, s)
        if not s or case in split_cases or case in ("hydrogen-contact-return-50ev","hydrogen-per-encounter-50ev","hydrogen-separated-phase-16","hydrogen-distorted-phase-16","hydrogen-ionization-spin","hydrogen-metastable-quench-yield","hydrogen-metastable-quench-ccc") or case.startswith(("hydrogen-resolved-n3-", "hydrogen-spectral-", "hydrogen-material-", "hydrogen-prompt-", "hydrogen-jpl-polarization-", "hydrogen-pair-")):
            parts = decisions(r)
            if parts is None:
                review.append(case)
            elif parts:
                if (all(x for _, x, _ in parts), all(y for _, _, y in parts)) != (h, s):
                    raise ValueError(f"Component verdicts disagree with {case}")
                if len({k for k, _, _ in parts}) != len(parts):
                    raise ValueError(f"Duplicate measurement label in {case}")
                all_scores.update({(case, "component", label): (x, y) for label, x, y in parts})
        for label, x, y in alternate_controls(r):
            all_scores[case, "calibration", label] = (x, y)
    return all_scores, review


def baseline(preparation):
    with (HERE / "priority.csv").open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    expected = {(r["case"], r["scope"], r["setting"]): r[preparation]
                for r in rows if r[preparation] != "-"}
    hashes = {r["case"]: r["protocol_sha256"] for r in rows if r["protocol_sha256"]}
    return expected, hashes


def assess(reports, preparation):
    indexed = {r["case"]: r for r in reports}
    expected, hashes = baseline(preparation)
    split = {c for c, scope, _ in expected if scope == "component"}
    scored, review = collect(reports, split)
    changed = {case for case, digest in hashes.items()
               if case in indexed and fingerprint(indexed[case]) != digest}
    changed.update(case for case in BEAM_CASES & indexed.keys()
                   if beam_control_digest(indexed[case]) != BEAM_CONTROL_DIGEST)
    required = expected.keys() | {key for key, (_, s) in scored.items() if s}
    targets = []
    for key in sorted(required):
        case, scope, label = key
        h, s = scored.get(key, (None, None))
        successor = None
        if case in changed:
            status = "protocol changed"
        elif key not in scored or not s:
            status = "missing reference pass"
        elif scope == "case" and expected.get(key) == "GAP" and h:
            status = "frozen verdict changed"
        elif h:
            status = "pass"
        elif expected.get(key) == "PASS":
            status = "regression"
        elif scope == "case" and case in REPLAYS:
            newer = indexed.get(REPLAYS[case])
            if (newer and newer["case"] not in changed and newer["status"] == "PASS"
                    and newer["standard"]["status"] == "PASS" and same_measurement(indexed[case], newer)):
                successor, status = newer["case"], "replayed"
            else:
                status = "open"
        elif scope in ("component", "calibration") and case in COMPONENT_REPLAYS:
            name = COMPONENT_REPLAYS[case]
            if (name in indexed and name not in changed and scored.get((name, scope, label)) == (True, True)
                    and same_measurement(indexed[case], indexed[name])):
                successor, status = name, "replayed"
            else:
                status = "open"
        else:
            status = "unscored" if h is None else "open"
        targets.append(dict(case=case, scope=scope, setting=label, candidate=h, reference=s,
                            status=status, replay=successor))
    adjudication.apply(targets, indexed, hashes.keys() - changed)
    unresolved = sum(t["status"] not in ("pass", "replayed", "merged") for t in targets)
    required_cases = {case for case, _, _ in required}
    protocols = {case: {"criterion": r["criterion"], "reference": r["standard"]["theory"],
                        "unit": r["comparison"]["unit"], "source": r["source"]}
                 for case, r in indexed.items() if case in required_cases}
    return dict(preparation=preparation, cases=len(reports), targets=targets, protocols=protocols,
                reference_passing_cases=sum(r["standard"]["status"] == "PASS" for r in reports),
                open_targets=unresolved, merged_targets=sum(t["status"] == "merged" for t in targets),
                merged_measurement=adjudication.evidence(), protocols_to_review=review,
                numerical_gate="open" if unresolved or review else "covered")
