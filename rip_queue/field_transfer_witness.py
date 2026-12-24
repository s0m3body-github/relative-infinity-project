"""Fit a two-population feasibility interval and carry it to earlier signed detectors."""

import argparse
import json
from pathlib import Path

import numpy as np

from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.distorted_return import model
from quantum.electron_current.collision_light.response.separated_pair import material
from quantum.electron_current.collision_light.response.spectral_target import reduce

from .backward_comparison import intervals
from .backward_exchange import RATIOS
from .encounter_eighth import CALIBRATION, GATE, ORIGIN
from .extended_beam_audit import REGISTER, bundle
from .field_activation import allowed_share, sector_masks, splice, training_loss
from .spin_transfer import detector
from .surface_exchange import paths

STATES = ("b>=6", "J>1")


def event_counts(packet, energy, rows, sel, coords, fraction):
    marks = [
        1 - sel["mark_probability"] + sel["mark_probability"] * complex(x, y)
        for x, y in zip(coords[::2], coords[1::2], strict=True)
    ]
    total = np.zeros((len(rows), 2))
    for p, w, marked in paths(packet, energy, sel, fraction):
        phases = marks if marked else [1] * 4
        by = {
            a: detector(
                [readout.amplitudes(p, energy, a, lmax=j) for j in (4, 16, 112)],
                phases[:2],
                True,
                p_phases=phases[2:],
            )
            for a in {r["angle"] for r in rows}
        }
        for i, r in enumerate(rows):
            z = by[r["angle"]]
            c = r["channel"]
            den = z["two_p"] if c in RATIOS else 1.0
            total[i] += w * np.array([z[c] * den, den])
    return total


def signed_transfer(n, energy, score, shares):
    field = model.FIELDS["channel"]
    cfg, direct, data = reduce.load(n, 40, energy, field.source(n, energy))
    modes = field.sectors(n, direct, data)
    ps = []
    for g in (0.0, model.load_fit(field)["primary"]["strength"]):
        blocks, defect = material.outgoing(modes, direct, g, model.SCALE)
        if defect > 2e-6:
            raise ArithmeticError("Open-channel flux imbalance")
        ps.append(reduce.low_columns(data, direct, cfg, blocks))
    inputs = score["inputs"]
    rows = score["rows"]
    sel = bundle(CALIBRATION, inputs[CALIBRATION])[1]["encounter-fractions.json"][
        "panels"
    ][f"{n}@{energy:g}"]["donors"]["singlet-ground"]
    coords = bundle(ORIGIN, inputs[ORIGIN])[1]["joint-orbital-phases.json"]["results"][
        "with_protected"
    ]["separate"]["point"]
    gates = bundle(GATE, inputs[GATE])[1]["encounter-threshold.json"]["trials"]
    (gate,) = [
        t
        for t in gates
        if t["protected"] == [246, 246]
        and t["radius"] == 1.5
        and t["sign"] == -1
        and t["donor"] == "singlet-ground"
    ]

    def counts(p):
        return event_counts(
            p, energy, rows, sel, coords, gate["fractions"][f"{energy:g}"]
        )

    old = counts(ps[1])
    baseline = old[:, 0] / old[:, 1]
    if not np.allclose(baseline, score["zero_values"], rtol=0, atol=1e-8):
        raise ArithmeticError("Old signed detector differs")
    masks = sector_masks(energy)
    v = [counts(splice(*ps, energy, masks[k])) for k in STATES]
    j4 = counts(splice(*ps, energy, masks["J=4"]))
    if not np.all(j4[:, 1] > 0):
        raise ArithmeticError("Invalid J=4 count denominator")
    samples = np.array([v[0] + alpha * (v[1] - v[0]) for alpha in shares])
    if not np.all(samples[:, :, 1] > 0):
        raise ArithmeticError("Invalid count denominator")
    y = samples[:, :, 0] / samples[:, :, 1]
    lo, hi = intervals(rows)
    old = (lo <= baseline) & (baseline <= hi)
    accepted = (lo <= y[1]) & (y[1] <= hi)
    return {
        "rows": [(r["angle"], r["channel"], r["panel"]) for r in rows],
        "prediction": y.tolist(),
        "baseline": baseline.tolist(),
        "j4_only": (j4[:, 0] / j4[:, 1]).tolist(),
        "bands": [lo.tolist(), hi.tolist()],
        "old_passes": int(old.sum()),
        "passes": int(accepted.sum()),
        "lost": np.flatnonzero(old & ~accepted).tolist(),
        "gained": np.flatnonzero(~old & accepted).tolist(),
    }


def replay(native):
    core = json.loads((REGISTER / "suspension-experiments.json").read_bytes())[
        "groups"
    ]["surfaces"]["jobs"]
    jobs = json.loads((REGISTER / "field-activation-runs.json").read_bytes())[
        "selective"
    ]
    panels = dict(native["panels"])
    for m in ("radial", "angular"):
        for e in (30, 50):
            d = bundle(jobs[f"selective-{m}-{e}"])[1]["selective-field.json"]
            panels[f"{m}@{e}"] = d["scores"]

    def archive(m, e):
        return bundle(core[f"surface-phase-{m}-{e}"])[1]["surface-counts.json"]

    def values(p):
        return np.array([p["profiles"][s]["orbitals"] for s in STATES])[:, :, 2]

    all_rows = []
    a = []
    b = []
    low = []
    high = []
    for key in ["radial@30", *[f"{m}@50" for m in ("34", "36", "radial", "angular")]]:
        m, e = key.split("@")
        lo, hi = intervals(archive(m, e)["rows"])
        panel = panels[key]["frozen"]
        v = values(panel)
        a.extend(v[0])
        b.extend(v[1])
        low.extend(lo)
        high.extend(hi)
        all_rows.extend((key, angle) for angle in panel["angles"])
    share = allowed_share(all_rows, a, b, low, high)
    l, h = share["allowed"]
    mid = (l + h) / 2
    checks = {}
    for key, p in panels.items():
        m, e = key.split("@")
        lo, hi = intervals(archive(m, e)["rows"])
        x, y = values(p["frozen"])
        v = x + mid * (y - x)
        checks[key] = {
            "angles": p["frozen"]["angles"],
            "sum": v.tolist(),
            "passes": int(((lo <= v) & (v <= hi)).sum()),
        }
    train = native["training"]
    v = values(panels["34@100"]["before_encounter"])
    objective = training_loss(
        v[0] + mid * (v[1] - v[0]),
        *[np.array(train[k]) for k in ("observed", "lower", "upper")],
    )
    signed = {
        f"{m}@{e:g}": signed_transfer(m, e, archive(m, f"{e:g}"), [l, mid, h])
        for m in (34, 36)
        for e in (16.5, 54.4)
    }
    return {
        "states": STATES,
        "share": share,
        "midpoint": mid,
        "checks": checks,
        "training_objective": objective,
        "signed": signed,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("native", type=Path)
    print(
        json.dumps(
            replay(json.loads(parser.parse_args().native.read_bytes())), allow_nan=False
        )
    )
