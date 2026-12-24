"""Find how large a collision interaction must be to reach the Williams counts."""

import sys
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import qmc
from quantum.electron_current.collision_light.readout import SPIN_WEIGHTS
from .exchange_moments import selected
from .backward_comparison import intervals
from .matrix_search import Detector
from .matrix_cross_target import ROBUST
from .parallel_reductions import parents
from .science import evidence, verdict

CAPS = (0.25, 0.5, 1.0, 2.0, 4.0, 8.0, 32.0)


def null_bound(detector, lo, hi):
    # ||(I+KG)^-1 K b|| <= C ||b|| /(1-C ||G||). Each spin and
    # sector may take its own real symmetric matrix within the same operator cap.
    terms = []
    limit = np.inf
    for g, x, basis in detector.modes:
        gn = np.linalg.norm(g, ord=2, axis=(1, 2))
        limit = min(limit, 1 / max(gn))
        size = np.linalg.norm(basis, axis=-1) * np.linalg.norm(x, axis=1)
        terms.append((gn, size))

    def excluded(c):
        radius = 1e-7 + sum(size * (c / (1 - c * gn)) for gn, size in terms)
        mag = abs(detector.base)
        small = (np.maximum(mag - radius, 0) ** 2 @ SPIN_WEIGHTS) * detector.speed
        large = ((mag + radius) ** 2 @ SPIN_WEIGHTS) * detector.speed
        s, p = small[:, 1], small[:, 2] + 2 * small[:, 3]
        S, P = large[:, 1], large[:, 2] + 2 * large[:, 3]
        lower = {"two_s": s, "excitation": s + p, "s_over_p": s / P}
        upper = {
            "two_s": S,
            "excitation": S + P,
            "s_over_p": np.divide(S, p, out=np.full_like(S, np.inf), where=p > 0),
        }
        return [
            i
            for i, (k, a) in enumerate(
                zip(detector.columns, detector.indices, strict=True)
            )
            if lower[k][a] > hi[i] or upper[k][a] < lo[i]
        ]

    low, high = 0.0, limit * (1 - 1e-10)
    if not excluded(low):
        return dict(cap=0.0, outside_rows=[])
    for _ in range(48):
        mid = (low + high) / 2
        if excluded(mid):
            low = mid
        else:
            high = mid
    low = max(0.0, low - 1e-9)
    return dict(cap=low, outside_rows=excluded(low))


def bounded(records, fit, cap):
    detectors = []
    lower = []
    upper = []
    obs = []
    bounds = {}
    rows = []
    for d in sorted(records, key=lambda r: r["model"]):
        rr = [r for r in d["rows"] if "data" in r]
        ids = selected(rr, *intervals(rr), "controls")
        rr = [rr[i] for i in ids]
        if len(rr) != 6:
            raise ValueError("Missing Williams counts")
        detector = Detector(d, rr)
        a, b = intervals(rr)
        bounds[d["model"]] = null_bound(detector, a, b)
        detectors.append(detector)
        lower.extend(a)
        upper.extend(b)
        obs.extend(r["data"]["observed"] for r in rr)
        rows.extend(dict(model=d["model"], **r) for r in rr)
    obs, lower, upper = map(np.asarray, (obs, lower, upper))

    def residual(p):
        z = np.hstack([d.predict("spin-exchange", p) for d in detectors]) - obs
        return z / np.where(z >= 0, upper - obs, obs - lower)

    w = np.zeros(4)
    best = float(np.max(abs(residual(w))))
    for block in np.array_split(
        (qmc.Sobol(4, scramble=True, seed=617).random_base2(15) * 2 - 1) * cap, 128
    ):
        scores = np.max(abs(residual(block)), axis=1)
        i = scores.argmin()
        if scores[i] < best:
            w = block[i]
            best = float(scores[i])
    grid = best

    def objective(p):
        r = residual(p)[0]
        return np.sign(r) * np.maximum(abs(r) - 1, 0)

    for start in [w, np.clip(fit["best"]["spin-exchange"]["strengths"], -cap, cap)]:
        opt = least_squares(
            objective, start, bounds=(-cap, cap), max_nfev=240, x_scale="jac"
        )
        candidates = np.vstack((start, opt.x))
        score = np.max(abs(residual(candidates)), axis=1)
        i = score.argmin()
        if score[i] < best:
            best = float(score[i])
            w = candidates[i]
    return dict(
        cap=cap,
        full_family_lower=bounds,
        rows=rows,
        grid_best=grid,
        best=best,
        parameters=w.tolist(),
        band_residual=residual(w)[0].tolist(),
    )


if __name__ == "__main__":
    source, value = sys.argv[1:]
    if source == "summary":
        pk, hs = parents("hydrogen-matrix-strength")
        out = {
            p["source"] + "/" + p["cap"]: {
                k: f["matrix-strength.json"][k]
                for k in ("best", "parameters", "full_family_lower")
            }
            for p, f in pk
        }
        if len(out) != 6 * len(CAPS):
            raise ValueError("Incomplete strength bounds")
        evidence("strength-summary", dict(inputs=hs, scores=out))
    else:
        pk, hs = parents(
            ("hydrogen-matrix-detector", "hydrogen-affinity-freeze"),
            revision_group=lambda p: "action" in p,
        )
        ds = [f["matrix-detector.json"] for p, f in pk if "action" not in p]
        (cal,) = [f["affinity-freeze.json"] for p, f in pk if "action" in p]
        if (
            {d["model"] for d in ds} != (ROBUST if source == "joint" else {source})
            or (cal["model"], cal["energy"]) != (source, 54.4)
            or any(d["energy"] != 54.4 for d in ds)
        ):
            raise ValueError("Mismatched interaction comparison")
        evidence(
            "matrix-strength",
            dict(inputs=hs, source=source, **bounded(ds, cal, float(value))),
        )
    verdict("diagnostic")
