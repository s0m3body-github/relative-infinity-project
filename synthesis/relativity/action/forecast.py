"""Predict omitted observing blocks, including the uncertainty of the training fit."""

import numpy as np
from functools import lru_cache
import sys
import json
from rip_queue.progress import report
from . import tracks as t, weighting, refit, beam, epochs, tied, covariance as c

STEPS = 65
OUTPUT = t.HERE / "forecast.npz"
RECORD = t.HERE / "forecast.json"
LABELS = ("plain", "offset", "F1", "F2", "F3", "F4", "printed", "timed")


def split(a, k):
    train = np.floor((a["mjd"] - 57405) / 365.25) != k
    valid = np.isin(a["group"], np.unique(a["group"][train]))
    return train, valid


def difference(X, Z, train, valid):
    # The two samples have the same identifiable coefficients. Use one
    # scaling in both determinants, allowing redundant jump columns.
    mag = np.linalg.norm(X[valid], axis=0)
    X = X[:, mag > 0] / mag[mag > 0]

    def solve(mask):
        u, s, _ = np.linalg.svd(X[mask], full_matrices=False)
        active = s > 1e-11
        u = u[:, active]
        y = Z[mask]
        residual = y - u @ (u.T @ y)
        return residual.T @ residual, 2 * np.log(s[active]).sum(), sum(active)

    a, b, c = solve(valid)
    x, y, z = solve(train)
    if c != z:
        raise ValueError("unidentifiable prediction")
    return a - x, b - y


def prepare(data):
    a = weighting.table(data)
    blocks = {k: c.calibration(a, k) for k in ("L", "S")}
    nuisance, obs, response, basis = t.arrays(a)
    dyn = (response.T[:, :, None] * basis[:, None, :]).reshape(len(obs), -1)
    sigma = a["sigma"] * a["weights"]
    full = np.ones(len(sigma), bool)
    results, summary = {}, {}
    sizes = [
        (int((~train).sum()), int((valid & ~train).sum()))
        for train, valid in (split(a, k) for k in range(6))
    ]
    print(sizes, flush=True)
    for source, W in [("table", None), ("shared", c.noise(blocks, 1, None))]:
        for label, x, y in weighting.configurations(a):
            N = nuisance if x is None else np.column_stack((nuisance, x))
            X = N / sigma[:, None]
            Z = (
                np.column_stack((obs, dyn, -a["y"] if y is None else y - a["y"]))
                / sigma[:, None]
            )
            if W:
                W(full, X)
                W(full, Z)
            logs = []
            for k in range(6):
                train, valid = split(a, k)
                if W:
                    W(valid, np.zeros((valid.sum(), 1)))
                    W(train, np.zeros((train.sum(), 1)))
                G, L = difference(X, Z, train, valid)
                # The last coefficient is one in every forecast.
                G[-1, -1] += L
                results[f"{source}/{label}/{k}"] = G
                R, B = difference(
                    np.column_stack((X, Z[:, :13])), Z[:, [-1]], train, valid
                )
                logs.append(float(R[0, 0] + B))
            print(source, label, round(sum(logs), 3), flush=True)
            summary[source + label] = logs
    record = dict(sizes=sizes, free=summary)
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            assert set(z.files) == set(results)
            for k, r in results.items():
                np.testing.assert_allclose(r, z[k], rtol=1.0e-6, atol=1.0e-6)
        saved = json.loads(RECORD.read_bytes())
        for k, r in summary.items():
            np.testing.assert_allclose(r, saved["free"][k], rtol=1.0e-7)
    else:
        np.savez_compressed(OUTPUT, **results)
        RECORD.write_text(json.dumps(record, indent=2) + "\n")


@lru_cache(maxsize=1)
def load():
    with np.load(OUTPUT) as z:
        return {
            source: np.array(
                [[z[f"{source}/{label}/{k}"] for label in LABELS] for k in range(6)]
            )
            for source in ("table", "shared")
        }


def score(p, name, I, d):
    q, rate, v = refit.model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)
    mask = tied.later(q) & (abs(rate + 5282) <= 4)
    mask[-1] = False
    i = -1 - STEPS + (STEPS - 1) // 4
    indices = np.r_[np.flatnonzero(mask), i]
    v = v[indices]
    # Forecast the physical series with published controls, without the
    # calibration trained on every year in action-refit.
    out = {}
    for source, G in load().items():
        result = np.array([np.sum((v @ g) * v, axis=1) for g in G.sum(axis=0)]).T
        delta = result[:-1] - result[:-1, [0]]
        forecasts = (G @ v[-1]) @ v[-1]
        np.testing.assert_allclose(
            forecasts.sum(axis=0), result[-1], atol=2.0e-6, rtol=0.0
        )
        out[source] = dict(
            total=len(delta),
            better=np.sum(delta < 0, axis=0).tolist(),
            best=np.bincount(
                np.argmin(result[:-1], axis=1), minlength=len(LABELS)
            ).tolist(),
            ranges=(
                [
                    list(map(float, row))
                    for row in [delta.min(axis=0), delta.max(axis=0)]
                ]
                if len(delta)
                else None
            ),
            example=forecasts.tolist(),
            compatible=bool(mask[i]),
        )
    return out


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = refit.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): score(p, name, I, d) for d in tied.DISTANCES
            }
            report(9 + len(models), 29, "predict six omitted years")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "forecast", STEPS)

    def summary(rows):
        bounds = [r["ranges"] for r in rows if r["ranges"]]
        return dict(
            total=sum(r["total"] for r in rows),
            best=np.sum([r["best"] for r in rows], axis=0).tolist(),
            better=np.sum([r["better"] for r in rows], axis=0).tolist(),
            ranges=(
                [np.min(bounds, axis=0)[0].tolist(), np.max(bounds, axis=0)[1].tolist()]
                if bounds
                else None
            ),
            worked=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))],
        )

    return dict(
        labels=LABELS,
        models={
            k: {
                str(d): {b: summary([r[k][str(d)][b] for r in cells]) for b in load()}
                for d in tied.DISTANCES
            }
            for k in epochs.KEYS
        },
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        with np.load(t.BUILD / "arrivals.npz") as data:
            prepare(dict(data))
    else:
        beam.dispatch("forecast", packet, reduce)
