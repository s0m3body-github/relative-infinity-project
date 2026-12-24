"""Small offline measurement fixtures for the phase step and precession tests."""

import csv
import gzip
from collections import defaultdict
from math import tau
from . import study


def run(case, parts=False):
    from simulator.evidence import Reading, Score, paired_report

    rows = []
    if case == "fid":
        name = "proton-phase-readout"
        criterion = "Beat the fixed-phase scalar in both channel directions on each reserved run."
        description = "Rigid quarter-turn of ideal quadrature receiver outputs"
        for run, rec in study.readings().items():
            if "-fid-" in run:
                rows.extend(study.fid(run, rec, [0]))
        baseline = "scalar"
    elif case == "reference":
        name = "proton-echo-reference"
        criterion = "Beat a zero missing-component forecast on each run using its separate reference phase."
        description = (
            "Projection on the static echo axis calibrated on the same training delays"
        )
        for run, rec in study.readings().items():
            if "-echo-" in run:
                for r in study.referenced(run, rec, [0]):
                    if r["conditioned"]:
                        rows.append(dict(r, standard=r["fixed"], zero=0))
        baseline = "zero"
    else:
        name = "proton-echo-precession"
        criterion = "Resolve all reserved means and beat the zero forecast on each run in both directions."
        description = "Sinusoidal quadrature least squares with the same independently measured carrier"
        traces = defaultdict(list)
        with gzip.open(study.HERE / "echo_samples.csv.gz", "rt") as stream:
            for r in csv.DictReader(stream):
                traces[r["run"], int(r["group"]), float(r["hz"])].append(
                    complex(float(r["i"]), float(r["q"]))
                )
        for (run, g, hz), s in traces.items():
            for ch in study.CHANNELS:
                src = [study.component(z, ch) for z in s]
                omega = tau * 0.0002 * hz
                pred, standard = None, None
                if hz:
                    pred, _ = study.time_forecast(src, omega, ch)
                    standard = study.average(study.waveform(src, omega, ch))
                rows.append(
                    dict(
                        run=run,
                        group=g,
                        source=ch,
                        observed=study.component(study.average(s), study.other(ch)),
                        prediction=pred,
                        standard=standard,
                        zero=0,
                    )
                )
        baseline = "zero"

    groups = defaultdict(list)
    for r in rows:
        groups[r["run"], r["source"] if case != "reference" else "selected"].append(r)

    def passes(group, key):
        return all(r[key] is not None for r in group) and study.error(group, key) < study.error(group, baseline)

    if parts:
        return [(f"{run}, {channel}", passes(group, "prediction"), passes(group, "standard"))
                for (run, channel), group in groups.items()]

    def score(key):
        failed = sum(not passes(group, key) for group in groups.values())
        return Score(
            [r[key] for r in rows],
            failed == 0,
            dict(
                subsets=len(groups),
                failed_subsets=failed,
                unresolved=sum(r[key] is None for r in rows),
            ),
        )

    obs = [
        Reading(
            f"{r['run']} group {r['group']} from {r['source']} {r.get('contrast','mean')}",
            r["observed"],
        )
        for r in rows
    ]
    return paired_report(
        name,
        "https://doi.org/10.5281/zenodo.4479048",
        criterion,
        description,
        "archived quadrature units",
        obs,
        score("prediction"),
        score("standard"),
        family="Proton magnetic resonance and receiver calibration",
    )
