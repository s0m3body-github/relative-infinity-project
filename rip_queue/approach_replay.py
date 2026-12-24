"""Refit each packet rule once, then score every complete beam without retuning."""

import argparse
from copy import deepcopy
import json
from pathlib import Path
import numpy as np
from . import (
    approach as a,
    approach_laws as laws,
    relative_fletcher as f,
    third_sweep,
    third_debit,
)
from .backward_ladder import values
from .data import save, sha
from .g_return import jsonable
from .radial_receipt import sign
from .radial_phase import summary

RADIAL = Path("repo/continuity/hydrogen-radial.json")
RELATIVE = RADIAL.with_name("hydrogen-relative.json")


def third_shell(n, packets, delta):
    d = third_sweep.packets()[str(n)]
    blocks = {}
    for key, row in d["blocks"].items():
        j = int(key)
        blocks[j] = []
        for target, l, pair, first in row:
            amp = np.array([complex(*z) for z in pair])
            if j in packets:
                w = packets[j]
                (i,) = np.nonzero((w["labels"] == (target, l)).all(axis=1))[0]
                np.testing.assert_allclose(w["start"][:, i], amp, atol=1e-8, rtol=0)
                amp += delta[j][0, :, i]
            blocks[j].append((target, l, amp.tolist(), first))
    return third_debit.measure(
        d["direct"], blocks, third_sweep.projections(str(n)), third_debit.readings()
    )


def verify(det, delta, y):
    # Independent reading through the archived detector, including the elastic wave.
    run = deepcopy(det.run)
    for j in delta:
        for col in run["partials"][str(float(det.e))][str(j)]["columns"]:
            for s in (0, 1):
                k = det.indices[j, *col[:2], s]
                v = complex(*col[2 + s]) + delta[j][0, s, k]
                col[2 + s] = [v.real, v.imag]
    rows = det.det.rows
    direct = values(run, det.e, rows)[1]
    np.testing.assert_allclose(direct, y[: len(rows)], atol=1e-9, rtol=0)


def fletcher(e, packets, delta, raw, data):
    weight = np.pi * (2 * np.arange(113) + 1) * f.readout.HARTREE_EV / (2 * e)
    ion = np.array(raw["ion"])
    for j, w in packets.items():
        active = w["orbitals"][w["labels"][:, 0], 2] > 0

        def count(z):
            return (abs(z[:, active]) ** 2).sum(axis=1)

        np.testing.assert_allclose(ion[j], count(w["start"]), atol=1e-8, rtol=0)
        ion[j] = count(w["start"] + delta[j][0])
    pair = weight @ ion
    y = f.spin.asymmetry(*pair)
    row = data.get(f"{e:g}")
    return dict(pair=pair, **(f.score(y, row) if row else dict(asymmetry=y)))


def replay(folder, train):
    targets = (12,) if train == 12 else (34, 36, 12)
    cases = sorted(
        set(
            (n, e)
            for group in ("main", "small", "spin")
            for n, e, _ in a.tasks(group, 0)
            if n in targets
        )
    )
    available = [
        (n, e)
        for n, e in cases
        if all((folder / a.name(n, e, j)).exists() for j in laws.SECTORS)
    ]
    if (train, 100.0) not in available:
        raise ValueError(f"Missing {train}-orbital training beam")
    training = laws.Detector(train, 100.0, laws.load(folder, train, 100.0))
    fits = {"bare": dict(strength=0.0)}
    for rule in laws.RULES:
        fits[rule] = laws.calibrate(training, rule)
    previous = json.loads(RELATIVE.read_bytes())
    rows = json.loads(RADIAL.read_bytes())["measurements"]
    rows["54.4"] = previous["observations"]
    data = previous["selection"]["fletcher"]["data"]
    ions = json.loads(f.FILE.read_bytes())
    wavefiles = [folder / a.name(n, e, j) for n, e in available for j in laws.SECTORS]
    report = dict(
        training_target=train,
        calibrations=fits,
        measurements=rows,
        fletcher=data,
        third=third_debit.readings() if train != 12 else [],
        missing=[s for s in cases if s not in available],
        inputs={
            p.name: sha(p)
            for p in (
                laws.donors.INPUT,
                RELATIVE,
                RADIAL,
                f.FILE,
                third_debit.FILE,
                *wavefiles,
            )
        },
        beams={},
        bracket={},
    )
    for n, e in available:
        key = f"{n}-{e:g}"
        packets = laws.load(folder, n, e)
        det = laws.Detector(n, e, packets) if e in a.BEAMS else None
        if not det:
            if sha(f.model.DATA / f"ion-{key}.json") != ions[key]["source"]:
                raise ValueError("Ionization archive changed")
        record = report["beams"][key] = dict(
            base_defect=det.base_defect if det else None, scores={}
        )
        for rule, fit in fits.items():
            delta, defect = laws.changes(
                packets, rule if rule != "bare" else laws.RULES[0], [fit["strength"]]
            )
            score = record["scores"][rule] = dict(flux_defect=defect)
            if det:
                y = det.predict(delta)
                if rule in ("bare", laws.RULES[0]):
                    verify(det, delta, y)
                table = rows[f"{e:g}"]
                errors = np.array([sign(r, t) for r, t in zip(table, y, strict=True)])
                mask = np.array([r["priority"] for r in table])
                np.testing.assert_array_equal(mask, (det.beam or det.det).mask)
                score.update(
                    prediction=y,
                    signed=errors,
                    priority=summary(errors[mask]),
                    all=summary(errors),
                )
                if e == 100:
                    np.testing.assert_allclose(
                        y[:25],
                        det.training(
                            rule if rule != "bare" else laws.RULES[0], [fit["strength"]]
                        )[0],
                        rtol=0,
                        atol=1e-10,
                    )
                    if n == train and rule != "bare":
                        np.testing.assert_allclose(
                            np.mean((2 * errors[:25]) ** 2) ** 0.5,
                            fit["rms_bars"],
                            rtol=0,
                            atol=1e-9,
                        )
                if e == 54.4 and n != 12:
                    score.update(third=third_shell(n, packets, delta))
            else:
                score.update(fletcher(e, packets, delta, ions[key], data))
    if all((34, e) in available for e in (55.4, 57.0, 58.6)):
        for rule in fits:
            trio = [
                report["beams"][f"34-{e:g}"]["scores"][rule] for e in (55.4, 57.0, 58.6)
            ]
            pair = np.array([1.0, 2.0, 1.0]) @ np.array([t["pair"] for t in trio])
            report["bracket"][rule] = dict(
                low=min(t["asymmetry"] for t in trio),
                high=max(t["asymmetry"] for t in trio),
                sampled=f.score(f.spin.asymmetry(*pair), data["57"]),
            )
    return jsonable(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--train", type=int, choices=(12, 34), default=34)
    args = parser.parse_args()
    report = replay(args.folder, args.train)
    save(args.output, report)
    print(len(report["beams"]), "beams scored,", len(report["missing"]), "outstanding")
