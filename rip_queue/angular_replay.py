"""Verify the angular bounds, the free fits and the flux-preserving witnesses."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from . import angular_reach, exit_phase
from .backward_ladder import score, values
from .data import save, sha
from .g_return import jsonable, polarimeter
from .phase_memory import HELD, reference_mask
from .replay_g_return import INPUTS, NODES, WORK, archive_packet, detector, packet
from .return_bounds import common_bound, forward_bound, verify_bound


def batches(work, name, wanted, identify):
    results = []
    for i, node in enumerate(NODES):
        path = work / node / (name + ".jsonl")
        records = [json.loads(line) for line in path.read_bytes().splitlines()]
        if [identify(r) for r in records] != list(wanted(i)):
            raise ValueError(f"Incomplete or mismatched {name} on {node}")
        results.extend(records)
    return results


def profiles(work, name):
    def tasks(i):
        if name == "exit-phase":
            return exit_phase.tasks(None, i, 16)
        return exit_phase.profiles(None, i, 6, single=name == "single")

    return batches(
        work,
        name,
        lambda i: (args[1:] for args in tasks(i)),
        lambda r: (
            r["first"],
            r["last"],
            r["family"],
            r["seed"],
            r["panel"],
            r.get("order", 0),
        ),
    )


def angular_counts(work):
    records = batches(
        work,
        "angular",
        lambda i: (args[1:] for args in angular_reach.trials(None, i, 64)),
        lambda r: (r["model"], tuple(r["sectors"]), r["seed"]),
    )
    counts = {}
    for r in records:
        if r["priority_total"] != 38:
            raise ValueError("Unexpected Williams priority table")
        label = ",".join(map(str, r["sectors"]))
        group = counts.setdefault(label, {})
        model = r["model"]
        group[model] = group.get(model, 0) + int(r["priority_pass"] == 38)
    return counts


def certificate(rows):
    common = common_bound()
    targets, higher = {}, {}
    for model in ("12", "34", "36", "radial", "angular", "g2"):
        d = (
            detector(archive_packet(), rows)
            if model == "g2"
            else packet(model, HELD, INPUTS)
        )
        if any(
            {
                k: a[k]
                for k in ("angle", "panel", "channel", "data", "bars", "reference")
            }
            != {
                k: b[k]
                for k in ("angle", "panel", "channel", "data", "bars", "reference")
            }
            for a, b in zip(d["rows"], rows, strict=True)
        ):
            raise ValueError("The reference or the reading changed with target size")
        base = {k: d[k] for k in ("energy", "angles", "base", "speed")}
        base["error_allowance"] = verify_bound(d, common)
        targets[model] = base
        higher[model] = forward_bound(d, 3, 15, 140)
    return dict(bound=common, targets=targets, through_three=higher)


def selected(records, panel):
    eligible = [r for r in records if r["panel"] == panel and r["loss"] <= 1]
    return min(
        eligible,
        key=lambda x: (len(x["coefficients"]), x["norm"], x["loss"], x["seed"]),
    )


def phase_model(work, r):
    return exit_phase.prepare(
        work / "bare.json", r["first"], r["last"], r["family"], r.get("order", 0)
    )


def direct(work, result, run, rows):
    model = phase_model(work, result)
    x = np.array(result["coefficients"])
    wave = exit_phase.rotate(run, HELD, model.names, model.phase @ x)
    by_angle, y = values(wave, HELD, rows)
    raw = polarimeter(wave)
    measured = np.r_[y, [r["prediction"] for r in raw]]
    defect = max(abs(measured - model.evaluate(x)[0]))
    if defect > 1e-10:
        raise ArithmeticError("Direct wave and fitted detector disagree")
    signed = (measured - model.obs) / np.where(
        measured >= model.obs, model.above, model.below
    )
    mask = model.training_mask(result["panel"])
    if abs(max(abs(signed[mask])) - result["loss"]) > 1e-8:
        raise ArithmeticError("Search score was not reproduced")
    return dict(
        fit=result,
        direct_defect=defect,
        raw=raw,
        at_140=by_angle[140],
        at_10=by_angle[10],
        detector=score(y, rows, list(range(len(rows)))),
    )


def withheld(work, records, panel):
    missed = Counter()
    qualifying = [x for x in records if x["panel"] == panel and x["loss"] <= 1]
    ratios = []
    totals = []
    for r in qualifying:
        model = phase_model(work, r)
        y = model.evaluate(np.array(r["coefficients"]))[0]
        signed = (y - model.obs) / np.where(y >= model.obs, model.above, model.below)
        if max(abs(signed[model.training_mask(panel)])) > 1:
            raise ArithmeticError("Training mismatch")
        for i in np.flatnonzero(model.mask & (abs(signed) > 1)):
            angle, channel = model.ix[0][i], model.ix[1][i]
            label = (
                model.rows[i]["panel"]
                if i < len(model.rows)
                else "raw " + model.channels[channel]
            )
            missed[f"{model.angles[angle]} {label}"] += 1
        ratios.append(
            next(
                y[i]
                for i, row in enumerate(model.rows)
                if row["angle"] == 140 and row["channel"] == "s_over_p"
            )
        )
        totals.append(
            next(
                y[i]
                for i, row in enumerate(model.rows)
                if row["angle"] == 10 and row["channel"] == "excitation"
            )
        )
        if int(sum(abs(signed[model.mask]) <= 1)) != r["priority"]:
            raise ArithmeticError("Held score mismatch")
    return dict(
        eligible=len(qualifying),
        passes=sum(r["priority"] == 54 for r in qualifying),
        misses=dict(missed),
        ratio_range=[min(ratios), max(ratios)],
        total_range=[min(totals), max(totals)],
    )


def summarize(work):
    run = archive_packet()
    rows = packet("34", HELD, INPUTS)["rows"]
    if json.loads((work / "bare.json").read_bytes()) != dict(run=run, rows=rows):
        raise ValueError("Unexpected phase baseline")
    if sum(reference_mask(rows)) != 38:
        raise ValueError("Unexpected priority table")
    smooth = profiles(work, "profiles") + profiles(work, "single")
    free = profiles(work, "exit-phase")
    holdouts = ("hold-ends", "hold-forward", "hold-backward")
    witnesses = {
        p: direct(work, selected(smooth, p), run, rows)
        for p in ("all", "joint", *holdouts)
        if any(r["panel"] == p and r["loss"] <= 1 for r in smooth)
    }
    counts = {
        name: {
            p: sum(r["loss"] <= 1 for r in batch if r["panel"] == p)
            for p in sorted({r["panel"] for r in batch})
        }
        for name, batch in (("independent", free), ("sine", smooth))
    }
    result = dict(
        detectors=sha(INPUTS / "manifest.json"),
        native=sha(work / "bare.json"),
        searches={
            f"{node}/{name}": sha(work / node / name)
            for node in NODES
            for name in (
                "angular.jsonl",
                "exit-phase.jsonl",
                "profiles.jsonl",
                "single.jsonl",
            )
        },
        rows=rows,
        certificate=certificate(rows),
        free=angular_counts(work),
        qualifiers=counts,
        withheld={p: withheld(work, smooth, p) for p in holdouts if p in witnesses},
        witnesses=witnesses,
    )
    save(work / "angular-reach.json", jsonable(result))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    args = parser.parse_args()
    summarize(args.work)
