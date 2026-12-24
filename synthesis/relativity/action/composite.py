"""A moving pair observed through two different constant-orbit procedures."""

import numpy as np
from rip_queue.progress import report
from . import (
    beam,
    epochs,
    refit as f,
    shared,
    tracks as t,
    weighting,
    tied,
    schedule as s,
    singha,
)

STEPS = 129
BRANCHES = ("retained", "inverse")
PROBES = ("nominal", "unique", "shared", "unique_shared", "linear", "trend", "session")


def control(z):
    # Shift of inferred constant elements in units of later errors.
    # Columns refer to the early epoch. Undo the 8200-orbit transfer.
    delta = np.zeros((len(z), 8))
    delta[:, 2:] = z[:, :6]
    return delta @ np.linalg.inv(t.TRANSFORM)


def test(p, name, I, d, steps, branch, diagnostic=None):
    initial, _, v = f.model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)
    if branch == "inverse":
        shift = control(
            s.coefficients(initial) @ np.array(s.load()["nominal"]["effect"]).T
        )
    elif branch == "retained":
        shift = np.zeros((len(v), 8))
    else:
        raise ValueError(branch)
    centered = v.copy()
    centered[:, :8] -= shift @ t.TRANSFORM
    u = np.clip(centered @ f.operator(d, True), -2, 2) - shift
    q, rate, w = f.model(p, name, I, u, d, True)
    co = s.coefficients(q)
    j = -1 - steps + (steps - 1) // 4
    old = (shared.prediction(w) + shared.OFFSET) / shared.ERROR
    prior = np.max(abs(old), axis=1) <= 2
    raw = tied.later(q) & (abs(rate + 5282) <= 4)
    operators = weighting.load()

    def maximum(key):
        return np.maximum.reduce([t.stat(w, r) for r in operators[key].values()])

    F1 = maximum("sharedF1")
    F4 = maximum("sharedF4")
    simple = F1 <= tied.LIMIT
    legacy = prior & raw & simple & (np.max(abs(u), axis=1) <= 2)
    out = {}
    masks = {}
    rows = {}
    A = np.stack([np.array(s.load()[k]["effect"]) for k in PROBES])
    z = co @ A.transpose(0, 2, 1)
    g = q["gamma"] + z[:, :, 6]
    h = q["observed"] + z[:, :, 7]
    inside = singha.classify(h.flatten(), g.flatten()).reshape(h.shape) > 0
    for m, key in enumerate(PROBES):
        values = z[m]
        slope = s.load()[key]["slope"]
        free = g[m]
        theta = h[m]
        fixed = free + slope * theta
        motion = u + control(values)
        later = (abs(free - 3593.1) <= 6.6) & (abs(theta - 5) <= 4.6) & inside[m]
        complete = later & (abs(fixed - 3586) <= 1.8)
        readings = np.column_stack(
            (
                (q["h3"] + values[:, 9] - 4.97) / 0.12,
                (q["zeta"] + values[:, 8] - 0.911) / 0.006,
                (rate + values[:, 10] + 5282) / 2,
            )
        )
        controls = (np.max(abs(readings), axis=1) <= 2) & (
            np.max(abs(motion), axis=1) <= 2 + 1.0e-7
        )
        masks[key] = complete & controls
        if key == "nominal":
            out.update(
                later_pair=later,
                three_clocks=complete & (abs(old[:, 8]) <= 2),
                elements=masks[key],
                earlier=prior & masks[key],
                linked=prior & simple & masks[key],
            )
        rows[key] = dict(
            free=float(free[j]),
            fixed=float(fixed[j]),
            theta=float(theta[j]),
            later=bool(later[j]),
            controls=bool(controls[j]),
            z=readings[j].tolist(),
            elements=motion[j].tolist(),
        )
    robust = prior & simple & np.logical_and.reduce(list(masks.values()))
    if diagnostic is not None:
        return diagnostic(w, co, robust, legacy, j)
    out.update(
        legacy=legacy,
        robust=robust,
        retained=robust & legacy,
        high_spin=robust & (F4 <= tied.LIMIT),
        earlier_shape=robust & (abs(q["zeta"] - 0.905) < 1.0e-10),
        later_shape=robust & (abs(q["zeta"] - 0.911) < 1.0e-10),
    )

    def record(i):
        return dict(
            earlier=float(3587.2 + 1.5 * old[i, 8]),
            old=old[i].tolist(),
            intrinsic=float(q["gamma"][i]),
            shape=float(q["zeta"][i]),
            u=u[i].tolist(),
            delta=float(q["delta"][i]),
            phase=float(q["phase"][i]),
            F1=float(F1[i]),
            F4=float(F4[i]),
            a=float(q["a"][i]),
            b=float(q["b"][i]),
            passed={k: bool(v[i]) for k, v in out.items()},
        )

    use = np.flatnonzero(robust[:-1])
    example = None
    if len(use):
        i = use[np.argmin(np.max(abs(u[use]), axis=1))]
        example = dict(
            record(i),
            free=g[:, i].tolist(),
            theta=h[:, i].tolist(),
            fixed=[
                float(g[m, i] + s.load()[k]["slope"] * h[m, i])
                for m, k in enumerate(PROBES)
            ],
        )
    return dict(
        counts={k: int(np.sum(z[:-1])) for k, z in out.items()},
        worked=dict(record(j), rows=rows),
        example=example,
    )


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = f.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): {b: test(p, name, I, d, steps, b) for b in BRANCHES}
                for d in tied.DISTANCES
            }
            report(9 + len(models), 29, "predict both clocks and the original fit")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "composite", STEPS)

    def summary(rows):
        return dict(
            counts={k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]},
            stars={k: sum(r["counts"][k] > 0 for r in rows) for k in rows[0]["counts"]},
            worked=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))],
        )

    return dict(
        labels=PROBES,
        models={
            k: {
                str(d): {b: summary([r[k][str(d)][b] for r in cells]) for b in BRANCHES}
                for d in tied.DISTANCES
            }
            for k in epochs.KEYS
        },
    )


if __name__ == "__main__":
    beam.dispatch("composite", packet, reduce)
