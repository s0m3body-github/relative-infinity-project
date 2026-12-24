"""One model, two timing estimators, correlated simultaneous exposures."""

import numpy as np
from functools import lru_cache
from rip_queue.progress import report
from . import tracks as t, beam, epochs, refit as f, tied, covariance, overlap

STEPS = f.STEPS
# Archived fit minus the rounded values in Table 4. Units as in tracks.UNIT.
OFFSET = np.array(
    [
        -0.0035123554321566,
        -0.0388327744192675,
        0.0502108798,
        -0.02609719,
        -0.06083111,
        0.173193,
        2.84647034349,
        -0.657902634982,
        0.009208010151,
        0.0001824950325559,
        0.004201079104066,
        0.196799263455,
    ]
)
ERROR = np.array([0.11, 1.2, 1.4, 0.3, 4.0, 14.0, 60.0, 20.0, 1.5, 0.009, 0.18, 5.0])


@lru_cache(maxsize=1)
def historical():
    r = t.load()["main"]
    X = np.delete(r[:, :13], 9, axis=1)
    scale = np.linalg.norm(X, axis=0)
    # Predict what a constant DDH fit with DTH fixed to zero will return.
    # Do not add the particular random residuals of the actual campaign.
    return (np.linalg.lstsq(X / scale, r[:, :-1], rcond=1e-12)[0] / scale[:, None]).T


def prediction(v):
    return v[:, :-1] @ historical()


def score(p, name, I, d, steps):
    v = f.model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)[2]
    u = np.clip(v @ f.operator(d, True), -2, 2)
    q, rate, w = f.model(p, name, I, u, d, True)
    new = tied.later(q) & (abs(rate + 5282) <= 4)
    new[-1] = False
    i = -1 - steps + (steps - 1) // 4
    profiles = dict(**covariance.load(), **overlap.load())
    z = (prediction(w) + OFFSET) / ERROR
    earlier = np.max(abs(z), axis=1) <= 2
    tests = dict(later=new, original=new & earlier)
    scope = dict()
    example = {}
    for label, operators in profiles.items():
        scores = np.column_stack([t.stat(w, operators[k]) for k in t.load()])
        scope[label] = scores.max(axis=1) <= tied.LIMIT
        tests[label] = new & scope[label]
        example[label] = scores[i].tolist()
    shape = abs(q["zeta"] - 0.911) <= 0.01200000001
    primary = new & earlier & shape & scope["measured"]
    joint = primary.copy()
    for k in (
        "short",
        "half",
        "low",
        "high",
        "offset",
        "guppi1",
        "vegas1",
        "half1",
        "half3600",
    ):
        joint &= scope[k]
    tests.update(
        primary=primary,
        joint=joint,
        early_shape=joint & (abs(q["zeta"] - 0.905) < 1e-10),
        late_shape=joint & (abs(q["zeta"] - 0.911) < 1e-10),
        interior=joint & (np.max(abs(u), axis=1) < 2),
        broad=joint & scope["guppi3600"] & scope["vegas3600"],
        complete=joint & np.all(list(scope.values()), axis=0),
    )
    return dict(
        counts={k: int(sum(x[:-1])) for k, x in tests.items()},
        example=example,
        passed={k: bool(x[i]) for k, x in tests.items()},
        old_z=z[i].tolist(),
        example_clock=float(3587.2 + 1.5 * z[i, 8]),
        later_clock=float(q["gamma"][i]),
    )


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = f.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): score(p, name, I, d, steps) for d in tied.DISTANCES
            }
            report(9 + len(models), 29, "correlated timing and historical estimates")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "shared", STEPS)

    def summary(rows):
        return dict(
            counts={k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]},
            stars={k: sum(r["counts"][k] > 0 for r in rows) for k in rows[0]["counts"]},
            worked=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))],
        )

    return dict(
        order=list(t.load()),
        models={
            k: {str(d): summary([r[k][str(d)] for r in cells]) for d in tied.DISTANCES}
            for k in epochs.KEYS
        },
    )


if __name__ == "__main__":
    beam.dispatch("shared", packet, reduce)
