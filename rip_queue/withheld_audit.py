"""Replay a fixed snapshot of the 140 degree search, keeping the original gate."""

import argparse
import json
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np

from . import withheld_wave as wave
from .data import members, save, sha
from .g_return import jsonable
from .parallel_reductions import verified_steps
from .phase_memory import reference_mask

REVISION = "f8b052e13d2dbc5ff51bb688545c024c16784aba"
RESULTS = Path("build/brain-compute/results")
INPUTS = Path("rip_queue/datasets/hydrogen-detectors.sha256")
training = cache(wave.Calibration)


@cache
def panel(model, energy):
    p = wave.packet(model, energy, wave.INPUTS)
    rows = p["rows"] if energy == 54.4 else wave.use_rows(p)
    lo, hi = wave.intervals(rows)
    return wave.Detector(p, rows), lo, hi, reference_mask(rows)


def pooled(trials, vectors, law, result):
    """Apply identical count and angle requirements regardless of training panel."""
    keep = np.ones(len(trials), dtype=bool)
    for energy, models in ((50, wave.MODELS), (100, wave.MODELS[:2])):
        for n in models:
            det, lo, hi, _ = panel(n, energy)
            y = det.predict("spin-matrix", vectors * wave.scale(law, energy))
            keep &= np.all((lo <= y) & (y <= hi), axis=1)
    result["both_counts"] = int(keep.sum())
    signals, passing = {}, {}
    all_five = keep.copy()
    for n in (*wave.MODELS, "12"):
        det, lo, hi, mask = panel(n, 54.4)
        y = det.predict("spin-matrix", vectors)
        valid = (lo <= y) & (y <= hi)
        signals[n] = y
        passing[n] = valid[:, mask].sum(axis=1)
        if n == "34":
            result["full_williams_34"] = int(sum(passing[n] == mask.sum()))
        if n == "12":
            continue
        held = np.array([r["angle"] == 140 for r in det.rows])
        np.testing.assert_array_equal(mask[held], [False, True, True, True, True])
        keep &= np.all(valid[:, held & mask], axis=1)
        all_five &= np.all(valid[:, held], axis=1)
    return [
        {
            "job": trials[i][0],
            "trial": trials[i][1],
            "law": law,
            "all_five": all_five[i],
            "predictions": {n: y[i] for n, y in signals.items()},
            "priority_passes": {n: s[i] for n, s in passing.items()},
        }
        for i in np.flatnonzero(keep)
    ]


def read(job, digest, recipe):
    path = RESULTS / (job + ".json")
    if sha(path) != digest:
        raise ValueError(f"Different receipt for {job}")
    x = json.loads(path.read_bytes())
    r = x["run"]
    if (r["id"], r["revision"], r["status"], r["recipe"]) != (
        job,
        REVISION,
        "completed",
        recipe,
    ) or not verified_steps(r, x["receipts"]):
        raise ValueError(f"Unverified run {job}")
    return x["files"]["withheld-wave.json"]["data"]


def details(job, trial, law):
    # This additional selection sees the held data. Keep it separate from eligibility.
    scores = wave.forecasts(wave.INPUTS, law, trial["strengths"])
    counts = {}
    controls = {}
    for model in (*wave.MODELS, "12"):
        packet = wave.packet(model, 54.4, wave.INPUTS)
        rows = [
            r
            for r in packet["rows"]
            if r["angle"] in (10, 100) and r["panel"] == "summed"
        ]
        y = wave.Detector(packet, rows).predict("spin-matrix", trial["strengths"])[0]
        controls[model] = [
            dict(
                angle=r["angle"],
                prediction=v,
                signed=v - r["data"]["observed"],
                reference=r["reference"],
                reference_signed=r["reference"] - r["data"]["observed"],
                **r["data"],
            )
            for r, v in zip(rows, y, strict=True)
        ]
        if model in ("34", "36"):
            packet = wave.packet(model, 100, wave.INPUTS)
            rows = wave.use_rows(packet)
            vals = wave.Detector(packet, rows).predict(
                "spin-matrix", np.array(trial["strengths"]) * wave.scale(law, 100)
            )[0]
            lo, hi = wave.intervals(rows)
            counts[model] = int(sum((lo <= vals) & (vals <= hi)))
    extra = min(counts.values()) == 25 and all(
        scores[n + "-50"]["within"] == 28
        and all(r["passes"] for r in scores[n + "-54.4"]["held"])
        for n in wave.MODELS
    )
    return {
        "job": job,
        "trial": trial,
        "law": law,
        "scores": scores,
        "counts100": counts,
        "controls": controls,
        "additional_checks": extra,
    }


def audit(job, files):
    if job not in files or not all(files.values()):
        raise ValueError(f"Incomplete group {job}")
    parents = {k: h for k, h in files.items() if k != job}
    runs = {k: read(k, h, "hydrogen-withheld-wave") for k, h in parents.items()}
    if sorted(r["shard"] for r in runs.values()) != list(range(len(runs))):
        raise ValueError("Missing or repeated search shard")
    keys = ("group", "panel", "law", "family", "cap")
    (params,) = {tuple(t[k] for k in keys) for t in runs.values()}
    group, panel, law, _, _ = params
    cal = training(wave.INPUTS, group, panel, law)
    mask = reference_mask([r for _, det in cal.detectors for r in det.rows])
    trials = []
    for k, t in runs.items():
        rounds, power = (2, 15) if t["shard"] == 0 else (wave.ROUNDS, wave.POWER)
        first = 120260000 + wave.ROUNDS * t["shard"]
        if (
            t["training_labels"] != [list(row) for row in cal.labels]
            or t["rounds"] != rounds
            or t["proposals_per_round"] != 2**power
            or [f["seed"] for f in t["finalists"]] != list(range(first, first + rounds))
            or t["best"] != min(t["finalists"], key=lambda r: (r["score"], r["seed"]))
        ):
            raise ValueError(f"Unexpected finalists in {k}")
        trials.extend((k, z) for z in t["finalists"])
    if len({t["seed"] for _, t in trials}) != len(trials):
        raise ValueError("Duplicate seed within a preparation")
    vectors = np.array([t["strengths"] for _, t in trials])
    err = cal.residual(vectors)
    loss = np.max(abs(err), axis=1)
    np.testing.assert_allclose(
        loss, [t["score"] for _, t in trials], atol=1e-8, rtol=1e-8
    )
    np.testing.assert_array_equal(
        np.sum(abs(err) <= 1, axis=1), [t["passes"] for _, t in trials]
    )
    best = min(runs, key=lambda k: (runs[k]["best"]["score"], runs[k]["best"]["seed"]))
    eligible = int(sum(loss <= 1))
    s = read(job, files[job], "hydrogen-withheld-wave-score")
    if (
        s["inputs"] != parents
        or s["eligible"] != eligible
        or s["scrambles"] != len(trials)
        or s["best"] != runs[best]["best"]
        or s["winning_shard"] != runs[best]["shard"]
        or s["forecasts"] != runs[best]["forecasts"]
    ):
        raise ValueError(f"Reduction mismatch in {job}")
    # Re-score saved finalists only against rows passed by their calibrated references.
    priority = np.max(abs(err[:, mask]), axis=1)
    selected = priority <= 1
    ratios = selected.copy()
    for model in ("34", "36"):
        packet = wave.packet(model, 54.4, wave.INPUTS)
        rows = [r for r in packet["rows"] if r["angle"] == 140]
        m = reference_mask(rows)
        np.testing.assert_array_equal(m, [False, True, True, True, True])
        if rows[-1]["channel"] != "s_over_p":
            raise ValueError("Missing ratio")
        lo, hi = wave.intervals(rows)
        y = wave.Detector(packet, rows).predict("spin-matrix", vectors)
        within = (lo <= y) & (y <= hi)
        selected &= np.all(within[:, m], axis=1)
        ratios &= within[:, -1]
    result = {
        "job": job,
        "complete": bool(files[job]),
        "params": dict(zip(keys, params, strict=True)),
        "proposals": sum(t["rounds"] * t["proposals_per_round"] for t in runs.values()),
        "finalists": len(trials),
        "eligible": eligible,
        "best": runs[best]["best"]["score"],
        "best_job": best,
        "priority_min": min(priority),
        "priority_pass": sum(priority <= 1),
        "priority_and_ratio": sum(ratios),
        "priority_and_held": sum(selected),
    }
    return (
        result,
        [details(*trials[i], law) for i in np.flatnonzero(selected)],
        pooled(trials, vectors, law, result),
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "index", type=Path, help="Snapshot JSON containing groups and replacements"
    )
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    index = json.loads(args.index.read_bytes())
    if index.get("revision", REVISION) != REVISION or index.get(
        "manifest", sha(INPUTS)
    ) != sha(INPUTS):
        raise ValueError("Snapshot settings changed")
    for path, digest in members(INPUTS).items():
        if sha(path) != digest:
            raise ValueError(f"Changed detector {path}")
    groups = index["groups"]
    scores, diagnostics, pool = [], [], []
    for job, files in groups.items():
        record, examples, common = audit(job, files)
        scores.append(record)
        diagnostics.extend(examples)
        pool.extend(common)
    expected = set(product(wave.TARGETS, wave.PANELS, wave.LAWS, wave.FREE, wave.CAPS))
    if (
        len(scores) != len(expected)
        or {tuple(s["params"].values()) for s in scores} != expected
    ):
        raise ValueError("Missing or repeated search settings")
    save(
        args.output,
        jsonable(
            {
                "revision": REVISION,
                "manifest": sha(INPUTS),
                "groups": groups,
                "replacements": index["replacements"],
                "scores": scores,
                "diagnostics": diagnostics,
                "rows": panel("34", 54.4)[0].rows,
                "pooled": pool,
            }
        ),
    )


if __name__ == "__main__":
    main()
