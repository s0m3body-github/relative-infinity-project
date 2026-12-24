"""Retrospective per-reading checks. Keep the registered tests unchanged."""
from collections import Counter
import csv
import json
from pathlib import Path

from rip_queue.science import evidence, verdict

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[3]
WALK = ROOT / "foundations/local_dynamics/motion_phase"
PULSE = ROOT / "quantum/energy_exchange/excitation_time/transfer"


def rows(path):
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def compare(label, observed, width, reference, candidate, **context):
    def score(factor):
        if width is None:
            return "unscored"
        ref = abs(reference - observed) <= factor * width
        new = abs(candidate - observed) <= factor * width
        return {(True, False): "reference_only", (True, True): "both_pass",
                (False, True): "candidate_only", (False, False): "both_miss"}[ref, new]

    return dict(label=label, observed=observed, width=width, reference=reference,
                candidate=candidate, reference_error=reference-observed,
                candidate_error=candidate-observed, one=score(1), two=score(2), **context)


def compare_walk():
    data = json.loads((HERE / "data/precision-and-return.json").read_text())
    study = data["capacity-joint-tags"]["report"]
    baseline = {(r["panel"], int(r["site"])): r
                for r in rows(WALK / "results/predictions.csv") if r["model"] == "local scattering"}
    observed = study["observations"]
    if len(baseline) != 76 or observed != rows(WALK / "data/karski.csv"):
        raise ValueError("Check the archived walk inputs")
    results = {}
    for variant in ("all", "nominal", "excitation_proxy"):
        selection, = study["selection"][variant]["joint"]
        comparisons = []
        for r in observed:
            panel, site = r["panel"], int(r["site"])
            original = baseline[panel, site]
            value = float(r["observed"])
            width = float(r["se"]) if r["se"] else None
            if (value != float(original["observed"]) or
                    width != (float(original["se"]) if original["se"] else None)):
                raise ValueError("Different observations")
            reference = float(original["standard"])
            old = float(original["predicted"])
            if abs(old - reference) > 1e-10:
                raise ValueError("Local scattering and ideal control differ")
            if panel == "4B":
                predictions = {k: v[site+6] for k, v in selection["returns"].items()}
            else:
                predictions = {panel: selection["panels"][panel][site+3]}
            for mode, prediction in predictions.items():
                if abs(prediction - value - selection["delta"][mode][site + (6 if panel == "4B" else 3)]) > 1e-10:
                    raise ValueError("Site ordering error")
                comparisons.append(compare(f"{panel}/{site}", value, width, reference,
                                           prediction, group=mode, training=panel == "1D",
                                           initial=old, initial_error=old-value))
        if len(comparisons) != 63 + 4*13:
            raise ValueError("Missing position or return")
        results[variant] = comparisons
    return results


def pulses():
    def read(name, key):
        data = json.loads((PULSE / "results" / name).read_text())
        return data["results"][key]

    device1 = read("receiver.json", "joint.json")["rows"][:2]
    settings = rows(PULSE.parent / "cheng-delay-candidates.csv")[:2]
    output = {"device1": []}
    for r, entry in zip(device1, settings, strict=True):
        if entry["device"] != "1" or float(entry["delay_ns"]) != r["reported_ns"]:
            raise ValueError("Device 1 order")
        pred = r["predictions"]
        output["device1"].append(compare(entry["setting"] + " GHz", r["reported_ns"],
                                         float(entry["printed_plus_minus_ns"]),
                                         pred["paper"]["clean"]["gaussian"],
                                         pred["finite"]["clean"]["gaussian"],
                                         group="clean", mean=pred["finite"]["mean"]["gaussian"]))

    study = read("branches.json", "branches.json")
    if len(set(study["indices"])) != 26:
        raise ValueError("Device 2 settings")
    for key in ("1", "124", "0", "123"):
        scores = study["controls"][key]["scores"]["population"]["clean"]
        # These arrays were measured minus model. Restore the same sign as the walk.
        pairs = zip(study["indices"], study["reported"], study["reported_widths"],
                    study["authors"]["legacy"]["printed_minus_model_ns"],
                    scores["legacy"]["printed_minus_model_ns"], strict=True)
        output["device2_" + key] = [
            compare(str(i), x, w if w > 0 else None, x-ref, x-new,
                    group="clean", power_dbm=study["powers"][i])
            for i, x, w, ref, new in pairs]
    return output


def main():
    report = {}
    for name, readings in {**compare_walk(), **pulses()}.items():
        groups = {}
        for group in sorted({r["group"] for r in readings}):
            groups[group] = {limit: dict(Counter(r[limit] for r in readings if r["group"] == group))
                             for limit in ("one", "two")}
        report[name] = dict(counts=groups, rows=readings)
    evidence("priority", report)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
