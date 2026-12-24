"""Comparison to the eleven free binary timing coefficients on the later visits."""

import numpy as np
from functools import lru_cache
import sys, json
from . import tracks as t, composite as m, visits, beam, graphic

OUTPUT = t.HERE / "influence.npz"
RECORD = t.HERE / "influence.json"
STEPS = 65


def training(A):
    X, y = A[:, :11], -A[:, -1]
    norms = np.linalg.norm(X, axis=0)
    Q, R = np.linalg.qr(X / norms)
    if np.linalg.cond(R) > 1.0e7:
        raise ValueError("unidentifiable visit")
    r = y - Q @ (Q.T @ y)
    return (
        np.linalg.solve(R, Q.T @ y) / norms,
        float(r @ r),
        float(2 * np.log(norms * abs(np.diag(R))).sum()),
    )


def prepare(grid, data):
    collection = {}
    visits.prepare(grid, data, collection)
    rows, results = {}, {}
    for case, series in collection.items():
        X = np.vstack([v for _, _, v in series])
        _, all_r, all_d = training(X)
        records = []
        for j, (group, epoch, V) in enumerate(series):
            beta, left, volume = training(
                np.vstack([v for k, (_, _, v) in enumerate(series) if k != j])
            )
            e = V[:, :11] @ beta + V[:, -1]
            records.append(
                dict(
                    band=group,
                    mjd=epoch,
                    n=len(V),
                    free=float(e @ e),
                    predictive=all_r - left + all_d - volume,
                    floor=left,
                )
            )
        assert len(records) == 30 and sum(r["n"] for r in records) == 5581
        rows[case] = records
        results[case] = np.stack([v.T @ v for _, _, v in series])
        r = visits.load()[case]
        np.testing.assert_allclose(
            results[case].sum(axis=0), r.T @ r, rtol=1.0e-7, atol=1.0e-7
        )
        np.testing.assert_allclose(
            all_r, np.sum(r[11:, -1] ** 2), atol=1.0e-6, rtol=0.0
        )
    if OUTPUT.exists():
        for k, (A, records) in load().items():
            np.testing.assert_allclose(A, results[k], rtol=1.0e-7, atol=1.0e-7)
            for x, y in zip(records, rows[k]):
                assert x["band"] == y["band"]
                for key in ["mjd", "free", "predictive", "floor", "n"]:
                    np.testing.assert_allclose(x[key], y[key], atol=1.0e-6, rtol=0.0)
    else:
        np.savez_compressed(OUTPUT, **results)
        RECORD.write_text(json.dumps(rows, indent=2) + "\n")


@lru_cache(maxsize=1)
def load():
    with np.load(OUTPUT) as a:
        return {k: (a[k], v) for k, v in json.loads(RECORD.read_bytes()).items()}


def compare(w, co, robust, legacy, j):
    eligible = robust & legacy
    eligible[-1] = False
    v = np.column_stack((w[:, 2:13], co, np.ones(len(w))))[
        np.r_[np.flatnonzero(eligible), j]
    ]
    out = {}
    for case, (A, records) in load().items():
        fixed = np.stack([np.sum((v @ g) * v, axis=1) for g in A], axis=1)

        def col(key):
            return np.array([r[key] for r in records])

        gap = fixed - col("predictive")
        raw = fixed - col("free")
        leave = fixed.sum(axis=1, keepdims=True) - fixed - col("floor")
        loss = gap.sum(axis=1)
        simple = raw.sum(axis=1)
        out[case] = dict(
            eligible=len(loss) - 1,
            win=int(sum(loss[:-1] < 0)),
            plain=int(sum(simple[:-1] < 0)),
            range=(
                [float(min(loss[:-1])), float(max(loss[:-1]))]
                if len(loss) > 1
                else None
            ),
            pointwise=np.sum(gap[:-1] < 0, axis=0).tolist(),
            worked=dict(
                eligible=bool(eligible[j]),
                gap=gap[-1].tolist(),
                raw=raw[-1].tolist(),
                omitted=leave[-1].tolist(),
                gain=float(-loss[-1]),
            ),
        )
    return out


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = m.epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = m.f.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): m.test(p, name, I, d, steps, "retained", diagnostic=compare)
                for d in m.tied.DISTANCES
            }
            m.report(9 + len(models), 29, "predict each later visit from the others")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "influence", STEPS)

    def summary(rows):
        bounds = [r["range"] for r in rows if r["range"]]
        return dict(
            **{k: sum(r[k] for r in rows) for k in ("eligible", "win", "plain")},
            span=(
                [min(b[0] for b in bounds), max(b[1] for b in bounds)]
                if bounds
                else None
            ),
            pointwise=np.sum([r["pointwise"] for r in rows], axis=0).tolist(),
            worked=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))][
                "worked"
            ],
        )

    return dict(
        models={
            k: {
                str(d): {b: summary([r[k][str(d)][b] for r in cells]) for b in load()}
                for d in m.tied.DISTANCES
            }
            for k in m.epochs.KEYS
        }
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        with np.load(t.BUILD / "ddgrid.npz") as d, np.load(graphic.CACHE) as data:
            prepare(dict(d), dict(data))
    else:
        beam.dispatch("influence", packet, reduce)
