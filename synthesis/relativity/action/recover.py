"""Identify the timing solution underlying Figure 2 from common arrivals."""

import json
import numpy as np
from . import tracks as t, weighting, channels, graphic

OUTPUT = t.HERE / "recovery.json"
ZERO = 3587.209208010151


def fit(X, Z, Y, mask, clock=None, weights=None):
    # Estimate the change of reduction. Residuals are in seconds, orbit
    # columns in tracks.UNIT. Do not treat this difference as fresh noise.
    D = np.column_stack([X, Z])
    target = Y.copy()
    keep = np.ones(D.shape[1], bool)
    beta = np.zeros(D.shape[1])
    if clock is not None:
        beta[-5:-3] = clock
        target -= D @ beta
        keep[-5:-3] = False
    w = np.ones(len(X)) if weights is None else weights
    A = D[mask] * w[mask, None]
    mag = np.linalg.norm(A, axis=0)
    keep &= mag > 0
    beta[keep] = (
        np.linalg.lstsq(A[:, keep] / mag[keep], target[mask] * w[mask], rcond=1e-11)[0]
        / mag[keep]
    )
    gap = Y - D @ beta
    return dict(
        n=int(sum(mask)),
        rms=float(np.mean(gap[mask] ** 2) ** 0.5),
        peak=float(max(abs(gap[mask]))),
        delta=beta[-11:].tolist(),
        trends=beta[-16:-11].tolist(),
    )


def trial(a, g):
    index = g["index"]
    distinct = graphic.distinct(g["earlier"])
    obs = t.arrays(a)[1]
    normal = t.arrays(a)[0]
    extra = next(x for k, x, _ in channels.settings(a) if k == "offset")
    spin, dm = channels.variations(a)
    X = np.column_stack([normal, obs[:, :2], extra, dm, spin])
    Y = a["y"][index] - g["earlier"][:, 1] * 1e-6
    use = np.zeros(len(Y), bool)
    use[distinct] = True
    j = np.bincount(index, minlength=len(a["mjd"]))
    assert len(distinct) == sum(j > 0)
    years = np.floor((a["mjd"][index] - 57405) / 365.25).astype(int)
    z = obs[index, 2:]
    D = X[index]
    w = 1 / g["earlier"][:, 2]
    out = {}
    for name, mask in [
        ("distinct", use),
        ("once", j[index] == 1),
        ("repeated", np.ones(len(index), bool)),
        ("weighted", use),
    ] + [(f"omit{k+1}", use & (years != k)) for k in range(6)]:
        out[name] = fit(D, z, Y, mask, weights=w if name == "weighted" else None)
    for name, gamma, theta in [
        ("published_zero", 3586.0, 0.0),
        ("published_free", 3593.1, 5.0),
    ]:
        out[name] = fit(D, z, Y, use, [gamma - ZERO, theta])
    # This additional control releases the fitted clock at theta=5.
    Z0 = z.copy()
    Z0[:, 7] = 0
    out["theta5"] = fit(D, Z0, Y - z[:, 7] * 5.0, use)
    out["theta5"]["delta"][7] = 5.0
    return dict(fits=out, counts=np.bincount(j).tolist())


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as a, np.load(graphic.CACHE) as g:
        out = trial(dict(a), dict(g))
    for k, q in out["fits"].items():
        print(
            k,
            q["n"],
            round(1e6 * q["rms"], 5),
            round(1e6 * q["peak"], 3),
            round(ZERO + q["delta"][6], 4),
            round(q["delta"][7], 5),
        )
    if OUTPUT.exists():
        saved = json.loads(OUTPUT.read_bytes())
        assert out["counts"] == saved["counts"]
        for k, r in out["fits"].items():
            for m in r:
                np.testing.assert_allclose(
                    r[m], saved["fits"][k][m], rtol=1.0e-5, atol=2.0e-8
                )
    else:
        OUTPUT.write_text(json.dumps(out, indent=2) + "\n")
