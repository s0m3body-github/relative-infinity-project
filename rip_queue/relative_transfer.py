"""Hold the complex collision correction fixed. No change of energy normalization."""

from collections import Counter
import json
import numpy as np
from . import (
    excitation_inverse as inv,
    excitation_donors as donors,
    third_sweep,
    third_debit,
)
from . import radial_phase as rp
from .return_bounds import angular_columns
from .relative_motion import ROOT
from .data import sha
from . import relative_ionization, relative_fletcher
from .radial_receipt import sign
from .backward_ladder import values


def transfer(key, fits, rows):
    data = rp.source(donors.INPUT)[key]
    energy = data["energy"]
    atom = key.split("-")[0]
    b = inv.beam(donors.INPUT, atom, 24) if energy == 54.4 else None
    d = b.det if b else rp.basis(donors.INPUT, key, 24)
    cols, names = angular_columns(energy, d.angles, d.speed, range(25))
    j, a, ell, s = np.array(names).T
    blocks = 2 * j + s
    raw = {
        (int(k), a, l, s): complex(*v)
        for k, row in data["run"]["partials"][str(float(energy))].items()
        for a, l, u, v, _ in row["columns"]
        for s, v in enumerate((u, v))
    }
    initial = np.array([raw[n] for n in names])
    room = np.array(
        [1 - abs(1 + raw[k, 0, k, s]) ** 2 for k in range(25) for s in (0, 1)]
    )
    weights = inv.beam(donors.INPUT, "34", 24).sqrtw
    kept = np.array([r["priority"] for r in rows])
    counts = []
    chosen = None
    for ix, f in enumerate(fits):
        x = np.array(f["x"])
        u, v = np.split(x, 2)
        dz = np.zeros_like(initial)
        dz[: len(u)] = (u + 1j * v) / weights[: len(u)]
        mask = np.arange(len(room)) < 2 * (f["last"] + 1)
        remaining = room - np.bincount(blocks, abs(initial + dz) ** 2)
        smallest = float(min(remaining[mask]))
        if ix == 0:
            chosen = dict(min_margin=smallest)
        if smallest < 0:
            counts.append(-1)
            continue
        if b:
            y = b.readings(np.r_[dz.real * weights, dz.imag * weights])[0]
        else:
            amp = d.base + cols @ dz
            y = d.detector(amp, np.zeros((*amp.shape, 1), complex))[0]
        signed = np.array([sign(r, t) for r, t in zip(rows, y, strict=True)])
        counts.append(int(sum(abs(signed[kept]) <= 1)))
        if ix == 0:
            if not b:
                from copy import deepcopy

                wave = deepcopy(data["run"])
                changes = dict(zip(names, dz, strict=True))
                for k in range(25):
                    for col in wave["partials"][str(float(energy))][str(k)]["columns"]:
                        if not col[0]:
                            continue
                        for spin in (0, 1):
                            v = complex(*col[2 + spin]) + changes[k, *col[:2], spin]
                            col[2 + spin] = [v.real, v.imag]
                direct = values(wave, energy, data["rows"])[1]
                if max(abs(direct - y)) > 1e-10:
                    raise ArithmeticError(
                        "Transfer replay differs from direct amplitudes"
                    )
            chosen.update(
                predictions=y, signed=signed, priority=rp.summary(signed[kept])
            )
    return dict(
        attempts=len(fits),
        feasible=sum(v >= 0 for v in counts),
        joint=counts.count(sum(kept)),
        total=sum(kept),
        selected=chosen,
        counts=counts,
    )


def choose(result, replay, original):
    totals = Counter()
    common = Counter()
    passing = []
    hist = {}
    for shard in (0, 1):
        parent = ROOT / f"donors-{shard}.jsonl"
        path = ROOT / f"third-{shard}.jsonl"
        result["files"][path.name] = sha(path)
        digest = sha(parent)
        waves = sha(third_debit.FILE)
        lines = [json.loads(line) for line in path.read_bytes().splitlines()]
        for (i, f), r in zip(third_sweep.eligible(parent), lines, strict=True):
            if (r["index"], r["source"], r["waves"]) != (i, digest, waves):
                raise ValueError("Different source or skipped candidate")
            key = f["donor"]
            totals[key] += 1
            n = 0
            low, high = 0.0, np.inf
            for z in r["scores"].values():
                rows = result["third_shell"]["rows"]
                errors = [
                    sign(a, b) for a, b in zip(rows, z["prediction"], strict=True)
                ]
                if (
                    max(abs(np.array(errors) - z["signed_bars"])) > 1e-10
                    or z["spread"] > 1e-9
                ):
                    raise ArithmeticError("Third-shell scores disagree")
                n += sum(abs(e) <= 2 for e in errors)
                low = max(low, z["common_scale"]["lower"])
                high = min(high, z["common_scale"]["upper"])
            hist.setdefault(key, Counter())[n] += 1
            if low <= high:
                common[key] += 1
            if n == 40:
                passing.append((f, shard, i, r["scores"]))
    # Retrospective choice on the two large targets. No other beam or target enters.
    if not passing or sum(totals.values()) != result["donors"]["passes"]:
        raise ValueError("Inventory mismatch")
    passing.sort(key=lambda t: t[0]["norm_sq"])
    f, shard, index, third = passing[0]
    if f["donor"] != "other" or any(t[0]["donor"] != "other" for t in passing):
        raise ValueError("Constant transfer defined for the pooled channels only")
    scores = {
        atom: replay(atom, f, result["observations"], True) for atom in ("34", "36")
    }
    again = third_sweep.score((index, f))["scores"]
    for atom in scores:
        np.testing.assert_allclose(
            again[atom]["prediction"], third[atom]["prediction"], atol=1e-10, rtol=0
        )
    controls = {
        key: transfer(
            key,
            [t[0] for t in passing],
            (
                result["observations"]
                if key.endswith("-54.4")
                else original[key.split("-")[1]]
            ),
        )
        for key in rp.source(donors.INPUT)
        if key.split("-")[0] in ("34", "36")
        and not key.endswith("-54.4")
        or key in ("12-54.4", "g2-54.4")
    }
    fle = relative_fletcher.forecast([t[0] for t in passing])

    def passes(v):
        return v is not None and abs(v["rev"]) <= 2 and abs(v["combined"]) <= 2

    ids = [
        i
        for i in range(len(passing))
        if all(
            passes(fle["runs"][a + "-" + e]["predictions"][i])
            for a in ("34", "36")
            for e in fle["data"]
        )
    ]
    # Retain the original choice alongside this explicitly retrospective alternative.
    lead = passing[ids[0]]
    fle.update(
        passing=ids,
        unique=len({tuple(passing[i][0]["x"]) for i in ids}),
        first=lead[0],
        third=lead[3],
        scores={
            a: replay(a, lead[0], result["observations"], True) for a in ("34", "36")
        },
    )
    return dict(
        unique=len({tuple(t[0]["x"]) for t in passing}),
        replayed=sum(totals.values()),
        by_donor=totals,
        common=common,
        hist=hist,
        nominal=len(passing),
        modes=Counter(t[0]["mode"] for t in passing),
        selected=f,
        index=index,
        shard=shard,
        third=third,
        scores=scores,
        order=[[s, i] for _, s, i, _ in passing],
        transfer=controls,
        fletcher=fle,
        ionization=relative_ionization.forecast([t[0] for t in passing]),
    )
