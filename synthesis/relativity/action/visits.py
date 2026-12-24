"""Radio pulse contrasts within the later visits, conditional on the plotted residual."""

import numpy as np
from functools import lru_cache
import sys, json
from . import (
    tracks as t,
    composite as m,
    schedule as s,
    overlap,
    graphic,
    recover,
    beam,
    tied,
)

OUTPUT = t.HERE / "visits.npz"
RECORD = t.HERE / "visits.json"
GROUPS = ("meerL", "meerS", "laterGBT")
STEPS = m.STEPS


def filter_visits(times, X, degree, sigma):
    visits = overlap.clusters(dict(mjd=times), np.arange(len(times)), 3600)
    out = X / sigma[:, None]
    for j in visits:
        x = times[j] - np.mean(times[j])
        series = np.polynomial.polynomial.polyvander(x, degree) / sigma[j, None]
        q, _ = np.linalg.qr(series)
        out[j] -= q @ (q.T @ out[j])
    return out, len(visits)


def prepare(d, data, visits=None):
    results = {}
    stats = {}
    fits = json.loads(recover.OUTPUT.read_bytes())["fits"]
    for case in [
        "linear",
        "constant",
        "quadratic",
        "repeats",
        "zero",
        "weighted",
        "once",
        "omit3",
        "post",
    ]:
        degree = {"constant": 0, "quadratic": 2}.get(case, 1)
        key = {
            "zero": "published_zero",
            "weighted": "weighted",
            "once": "once",
            "omit3": "omit3",
        }.get(case, "distinct")
        delta = np.array(fits[key]["delta"])
        count = len(data["index"])
        parts = []
        for k in GROUPS:
            rows = data[k]
            selected = (
                np.arange(len(rows)) if case == "repeats" else graphic.distinct(rows)
            )
            if case == "post":
                selected = selected[rows[selected, 0] > 59594.0]
            dates, y, err = rows[selected].T
            j = selected + count
            count += len(rows)
            np.testing.assert_array_equal(d["times"][j], dates)
            B = d["design"][j]
            r = np.column_stack([d["response"][:, j].T * 1e-6, B[:, :2]])
            basis = np.polynomial.chebyshev.chebvander(s.scaled(dates), s.N - 1)
            dynamic = (r[:, :, None] * basis[:, None, :]).reshape(len(j), -1)
            X = np.column_stack([B, dynamic, -(y * 1e-6 + B @ delta)])
            A, n = filter_visits(dates, X, degree, err * 1e-6)
            if visits is not None and case in ("linear", "constant", "quadratic"):
                groups = overlap.clusters(dict(mjd=dates), np.arange(len(dates)), 3600)
                for idx in groups:
                    visits.setdefault(case, []).append(
                        (k, float(min(dates[idx])), A[idx])
                    )
            parts.append(A)
            if case == "linear":
                stats[k] = dict(
                    records=len(j), visits=n, rms=float(np.mean((y / err) ** 2) ** 0.5)
                )
                results[k] = np.linalg.qr(A, mode="r")
        if count != len(d["times"]):
            raise ValueError("unmatched epochs")
        results[case] = np.linalg.qr(np.vstack(parts), mode="r")
    for k, r in results.items():
        rank = np.linalg.matrix_rank(r[:11, :11])
        if rank != 11:
            raise ValueError("orbital response")
        stats.setdefault(k, {}).update(
            floor=float(np.sum(r[11:, -1] ** 2)),
            condition=float(
                np.linalg.cond(r[:11, :11] / np.linalg.norm(r[:11, :11], axis=0))
            ),
        )
    print(stats)
    if OUTPUT.exists():
        for k, r in results.items():
            np.testing.assert_allclose(
                r.T @ r, load()[k].T @ load()[k], rtol=1.0e-6, atol=1.0e-6
            )
    else:
        np.savez_compressed(OUTPUT, **results)
        RECORD.write_text(json.dumps(stats, indent=2) + "\n")


@lru_cache(maxsize=1)
def load():
    with np.load(OUTPUT) as z:
        return dict(z)


def evaluate(w, co, robust, legacy, j):
    v = np.column_stack((w[:, 2:13], co, np.ones(len(w))))
    scores = {}
    for name, r in load().items():
        val = v @ r.T
        scores[name] = np.sum(val**2, axis=1) - np.sum(r[11:, -1] ** 2)
    all_scores = np.stack(list(scores.values()))
    use = robust & legacy
    use[-1] = False
    tests = dict(
        previous=use,
        primary=use & (scores["linear"] <= tied.LIMIT11),
        variants=use & np.all(all_scores <= tied.LIMIT11, axis=0),
    )
    tests.update({k: use & (v <= tied.LIMIT11) for k, v in scores.items()})
    tests["distinct"] = use & np.logical_and.reduce(
        [v <= tied.LIMIT11 for k, v in scores.items() if k != "repeats"]
    )
    i = int(np.argmin(np.where(use, scores["linear"], np.inf)))
    return dict(
        counts={k: int(sum(x[:-1])) for k, x in tests.items()},
        best=(
            dict(index=i, scores={k: float(b[i]) for k, b in scores.items()})
            if use.any()
            else None
        ),
        worked=dict(
            previous=bool(use[j]), scores={k: float(v[j]) for k, v in scores.items()}
        ),
        ranges=(
            {k: [float(min(b[use])), float(max(b[use]))] for k, b in scores.items()}
            if use.any()
            else {}
        ),
    )


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = m.epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = m.f.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): m.test(p, name, I, d, steps, "retained", diagnostic=evaluate)
                for d in tied.DISTANCES
            }
            m.report(
                9 + len(models), 29, "assess new arrivals within each receiver visit"
            )
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "visits", STEPS)

    def summary(rows):
        bounds = [r["ranges"] for r in rows if r["ranges"]]
        return dict(
            best=min(
                (
                    dict(r["best"], star=list(star))
                    for star, r in zip(beam.e.stars.GRID, rows)
                    if r["best"]
                ),
                key=lambda x: x["scores"]["linear"],
                default=None,
            ),
            counts={k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]},
            ranges=(
                {
                    k: [min(v[k][0] for v in bounds), max(v[k][1] for v in bounds)]
                    for k in load()
                }
                if bounds
                else {}
            ),
            worked=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))][
                "worked"
            ],
        )

    return dict(
        models={
            k: {str(d): summary([r[k][str(d)] for r in cells]) for d in tied.DISTANCES}
            for k in m.epochs.KEYS
        }
    )


if __name__ == "__main__":
    if sys.argv[1:] == ["prepare"]:
        with np.load(t.BUILD / "ddgrid.npz") as d, np.load(graphic.CACHE) as data:
            prepare(dict(d), dict(data))
    else:
        beam.dispatch("visits", packet, reduce)
