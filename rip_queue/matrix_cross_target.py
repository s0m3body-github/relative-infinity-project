"""Cross-check an angularly selected interaction across independent beams and targets."""

import sys
import numpy as np
from scipy.optimize import least_squares
from .exchange_moments import selected
from .backward_comparison import intervals
from .matrix_search import Detector, DIMENSIONS, trials, SHARDS
from .matrix_transfer import forecast, freeze
from .parallel_reductions import parents
from .interior_joint import ENERGIES
from .science import evidence, verdict

ROBUST = {"34", "36", "radial", "angular"}


def robust(records, seeds, family, shard):
    records = sorted(records, key=lambda r: r["model"])
    if (
        {r["model"] for r in records} != ROBUST
        or len(records) != 4
        or any(r["energy"] != 54.4 for r in records)
    ):
        raise ValueError("Four atomic preparations required")
    dlist = []
    labels = []
    obs = []
    lo = []
    hi = []
    for d in records:
        rows = [r for r in d["rows"] if "data" in r]
        ids = selected(rows, *intervals(rows), "controls")
        rows = [rows[i] for i in ids]
        if len(rows) != 6:
            raise ValueError("Missing six angular controls")
        dlist.append(Detector(d, rows))
        a, b = intervals(rows)
        lo.extend(a)
        hi.extend(b)
        obs.extend(r["data"]["observed"] for r in rows)
        labels.extend(dict(target=d["model"], **r) for r in rows)
    obs, lo, hi = map(np.asarray, (obs, lo, hi))

    def predict(p):
        return np.hstack([d.predict(family, p) for d in dlist])

    def resid(p):
        diff = predict(p) - obs
        return diff / np.where(diff >= 0, hi - obs, obs - lo)

    def objective(r):
        return np.max(abs(r), axis=1)

    w = np.zeros(DIMENSIONS[family])
    best = float(objective(resid(w))[0])
    passed = 0
    for block in np.array_split(trials(family, shard), 128):
        scores = objective(resid(block))
        passed += int(sum(scores <= 1))
        i = scores.argmin()
        if scores[i] < best:
            w = block[i].copy()
            best = float(scores[i])
    grid_best = best
    # Include the single-target witnesses as starting points in separate shards.
    starts = [w]
    if shard < len(seeds):
        starts.append(
            np.asarray(
                sorted(seeds, key=lambda s: s["model"])[shard]["best"][family][
                    "strengths"
                ]
            )
        )
    for start in starts:

        def fun(p):
            r = resid(p)[0]
            return np.sign(r) * np.maximum(abs(r) - 1, 0)

        opt = least_squares(fun, start, max_nfev=160, x_scale="jac")
        candidates = np.vstack((start, opt.x))
        v = objective(resid(candidates))
        i = v.argmin()
        if v[i] < best:
            best = float(v[i])
            w = candidates[i]
    return dict(
        model="joint",
        energy=54.4,
        family=family,
        shard=shard,
        trials=2**15,
        sampled_passes=passed,
        score=best,
        grid_best=grid_best,
        strengths=w.tolist(),
        prediction=predict(w)[0].tolist(),
        rows=labels,
        band_residual=resid(w)[0].tolist(),
    )


def summary(panels, source):
    if {(d["model"], d["energy"]) for d in panels} != {
        (m, e) for m, es in ENERGIES.items() for e in es
    } or any(d["source"] != source for d in panels):
        raise ValueError("Missing or inconsistent transfer panels")
    out = {}
    for name in panels[0]["scores"]:
        scores = {}
        for d in panels:
            if d["blind"]:
                continue
            v = d["scores"][name]
            scores[f"{d['model']}@{d['energy']:g}"] = dict(
                total=v["total"],
                all_six=v["williams_selected"],
                priority=v["priority"],
                required=d["priority_count"],
                protected_lost=d["protected_count"] - v["protected"],
            )
        out[name] = scores
    return out


if __name__ == "__main__":
    mode, *args = sys.argv[1:]
    if mode == "search":
        family, b = args
        pk, hs = parents(
            ("hydrogen-matrix-detector", "hydrogen-matrix-freeze"),
            revision_group=lambda p: "action" in p,
        )
        ds = [f["matrix-detector.json"] for p, f in pk if "action" not in p]
        seeds = [f["matrix-freeze.json"] for p, f in pk if "action" in p]
        if {s["model"] for s in seeds} != ROBUST | {"12"} or any(
            s["energy"] != 54.4 for s in seeds
        ):
            raise ValueError("Wrong witness seeds")
        out = robust(ds, seeds, family, int(b))
    elif mode == "freeze":
        pk, hs = parents("hydrogen-matrix-robust")
        out = freeze([f["target-search.json"] for _, f in pk], "joint", 54.4)
    elif mode == "forecast":
        source, model, e = args
        pk, hs = parents(
            (
                "hydrogen-matrix-freeze",
                "hydrogen-matrix-robust-freeze",
                "hydrogen-matrix-detector",
            ),
            revision_group=lambda p: "action" in p,
        )
        fs = {k: v for _, f in pk for k, v in f.items()}
        d = fs["matrix-detector.json"]
        cal = (
            fs["target-freeze.json"] if source == "joint" else fs["matrix-freeze.json"]
        )
        if (d["model"], d["energy"]) != (model, float(e)):
            raise ValueError("Wrong forecast")
        out = dict(source=source, **forecast(d, cal, calibration=(source, 54.4)))
    else:
        (source,) = args
        pk, hs = parents("hydrogen-matrix-cross-forecast")
        out = dict(
            source=source,
            results=summary([f["target-forecast.json"] for _, f in pk], source),
        )
    evidence("target-" + mode, dict(inputs=hs, **out))
    verdict("diagnostic")
