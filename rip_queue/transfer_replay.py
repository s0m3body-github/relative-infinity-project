"""Re-evaluate satellite finalists against the reference and the signed readings."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import anchored_exchange as anchor
from . import phase_transfer as phase
from .angular_replay import batches
from .backward_ladder import score, values
from .data import save, sha
from .exit_phase import rotate
from .g_return import ENERGIES, jsonable, polarimeter
from .interior_detector import observables
from .matrix_search import Detector, couplings
from .phase_memory import HELD, reference_mask
from .replay_g_return import INPUTS, NODES, WORK, packet
from .shape_beams import start_point


def strengths(fit, energy):
    p = fit["exponent"]
    delta = np.asarray(fit["delta"])
    if p is None:
        return anchor.coefficients(fit["law"], energy, delta)
    return (
        start_point("calibration", "constant")
        + anchor.power_fraction(p, energy) * delta
    )


def matrix_score(d, p):
    """Reconstruct the projected waves with general complex linear solves."""
    rows = d["rows"]
    det = Detector(d, rows)
    a = det.base.copy()
    for j, (g, source, basis) in enumerate(det.modes):
        k = couplings("spin-matrix", p[None], j)[0]
        for spin in (0, 1):
            s = np.linalg.solve(
                np.eye(len(g[spin])) + k[spin] @ g[spin], -k[spin] @ source[spin]
            )
            a[:, :, spin] += basis[:, :, spin] @ s
    table = {
        angle: observables(z[None], speed)
        for angle, z, speed in zip(det.angles, a, det.speed, strict=True)
    }
    y = np.array([table[r["angle"]][r["channel"]][0] for r in rows])
    diff = np.max(abs(y - det.predict("spin-matrix", p)[0]) / (1 + abs(y)))
    if diff > 1e-9:
        raise ArithmeticError("Projected spin response was not reproduced")
    return dict(replay_defect=diff, **score(y, rows, list(range(len(rows)))))


def anchor_score(work):
    def expected(i):
        return [r[1:] for r in anchor.jobs(None, i, 17, 32)]

    def identify(r):
        return r["law"], r["family"], r["cap"], r["seed"], r["power"]

    initial = batches(work, "anchored", expected, identify)
    refined = batches(
        work,
        "refined",
        lambda i: (r + (v,) for r in expected(i) for v in (False, True)),
        lambda r: identify(r) + (r["exponent"] is not None,),
    )
    eligible = sorted((r for r in refined if r["loss"] <= 1), key=lambda r: r["loss"])
    tables = {}
    for fit in eligible:
        outcomes = fit["scores"] = {}
        train = []
        for model in ("34", "36", "12", "angular", "radial"):
            for e in ENERGIES:
                key = f"{model}-{e:g}"
                if not (INPUTS / (key + ".json")).is_file():
                    continue
                d = packet(model, e, INPUTS)
                tables[key] = d["rows"]
                outcomes[key] = matrix_score(d, strengths(fit, e))
                if model in ("34", "36") and e in (16.5, 30, 50):
                    train.extend(
                        np.array(outcomes[key]["signed_widths"])[
                            reference_mask(d["rows"])
                        ]
                    )
        if (
            len(train) != 140
            or max(abs(np.array(train))) > 1
            or abs(max(abs(np.array(train))) - fit["loss"]) > 1e-8
        ):
            raise ArithmeticError("Training result was not reproduced")
    return dict(
        trials=len(initial),
        proposals=sum(2 ** r["power"] for r in initial),
        initial_best=min(x["loss"] for x in initial),
        refinements=len(refined),
        measurements=tables,
        eligible=eligible,
    )


def phase_score(path, fit):
    out = {}
    models = phase.models(path, fit["last"], fit["family"], fit["order"], fit["law"])
    x = np.array(fit["coefficients"])
    for key, d in phase.source(path).items():
        beam = models[key]
        run = rotate(d["run"], d["energy"], beam.names, beam.phase @ x)
        angles, y = values(run, d["energy"], d["rows"])
        raw = polarimeter(run) if d["energy"] == HELD else []
        measured = np.r_[y, [r["prediction"] for r in raw]]
        defect = max(abs(measured - beam.evaluate(x)[0]))
        if defect > 1e-9:
            raise ArithmeticError("Phase transfer disagrees with direct readout")
        out[key] = dict(
            direct_defect=defect,
            raw=raw,
            at_140=angles.get(140),
            at_10=angles.get(10),
            **score(y, d["rows"], list(range(len(y)))),
        )
    return out


def phase_summary(work, name="cross"):
    path = work / ("cross.json" if name == "cross" else "low.json")
    repeats = {"cross": 6, "low": 4, "other": 8}[name]
    records = batches(
        work,
        name,
        lambda i: (r[1:] for r in phase.jobs(path, i, repeats, name == "other")),
        lambda r: (r["last"], r["family"], r["order"], r["law"], r["seed"], r["panel"]),
    )
    joint = json.loads((work / "angular-reach.json").read_bytes())["witnesses"][
        "joint"
    ]["fit"]
    results = (
        {"frozen": phase_score(path, dict(joint, law="constant"))}
        if name == "cross"
        else {}
    )
    for panel in sorted({r["panel"] for r in records}):
        choices = [r for r in records if r["panel"] == panel]
        best = min(
            choices, key=lambda x: (x["loss"], len(x["coefficients"]), x["seed"])
        )
        results[panel] = dict(
            trials=len(choices),
            eligible=sum(r["loss"] <= 1 for r in choices),
            passed_all=sum(passed(r) for r in choices),
            best=best,
            direct=phase_score(path, best),
        )
    return results


def passed(r):
    return all(
        v["priority"] == v["total"]
        for key, v in r["results"].items()
        if not key.startswith("12-")
    )


def compression(work):
    def wanted(i):
        tasks = phase.reductions(None, i, 6, work / NODES[i] / "cross.jsonl")
        for job in tasks:
            yield (*job[1:7], phase.retained(*job[7:]).tolist(), job[-1])

    def identify(r):
        return (
            r["last"],
            r["family"],
            r["order"],
            r["law"],
            r["seed"],
            r["panel"],
            r["retained"],
            r["method"],
        )

    records = batches(work, "reduced", wanted, identify)
    eligible = [r for r in records if r["loss"] <= 1]
    joint = [r for r in eligible if passed(r)]
    key = lambda r: (len(r["retained"]), r["loss"])
    simplest = min(eligible, key=key)
    # This second example is selected after reading the reserved measurements.
    example = min(joint, key=key)
    return dict(
        trials=len(records),
        eligible=len(eligible),
        joint=len(joint),
        simplest=simplest,
        post_selected=example,
        direct=phase_score(work / "cross.json", example),
    )


def fold_scores(work):
    records = batches(
        work,
        "folds",
        lambda i: (r[1:] for r in phase.folds(None, i, 16)),
        lambda r: (r["last"], r["family"], r["order"], r["law"], r["seed"], r["panel"]),
    )
    out = {}
    for family, order in (("spin", 16), ("split", 12)):
        beams = phase.models(work / "cross.json", 40, family, order, "constant")
        results = out[family] = {}
        for panel in sorted({r["panel"] for r in records}):
            winner = min(
                (r for r in records if r["family"] == family and r["panel"] == panel),
                key=lambda r: (r["loss"], r["seed"]),
            )
            x = np.array(winner["coefficients"])
            results[panel] = dict(seed=winner["seed"], training=winner["loss"], held={})
            training = []
            for name, model in beams.items():
                errors = model.residual(x)[0]
                use = model.training_mask(panel if name.endswith("54.4") else "all")
                if not name.startswith("12-"):
                    training.extend(errors[use])
                if name.endswith("54.4"):
                    reserved = model.mask & ~use
                    results[panel]["held"][name] = dict(
                        signed=errors[reserved].tolist(),
                        indices=np.flatnonzero(reserved).tolist(),
                        passes=int(sum(abs(errors[reserved]) <= 1)),
                        count=int(sum(reserved)),
                    )
            if abs(max(abs(np.array(training))) - winner["loss"]) > 1e-8:
                raise ArithmeticError("Unexpected fold score")
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--work", type=Path, default=WORK)
    work = parser.parse_args().work
    result = dict(
        searches={
            f"{n}/{t}": sha(work / n / t)
            for n in NODES
            for t in (
                "cross.jsonl",
                "anchored.jsonl",
                "refined.jsonl",
                "reduced.jsonl",
                "folds.jsonl",
                "low.jsonl",
                "other.jsonl",
            )
        },
        inputs=sha(work / "cross.json"),
        low_inputs=sha(work / "low.json"),
        low=phase_summary(work, "low"),
        other=phase_summary(work, "other"),
        anchored=anchor_score(work),
        phases=phase_summary(work),
        folds=fold_scores(work),
        reduced=compression(work),
    )
    save(work / "transfer.json", jsonable(result))
