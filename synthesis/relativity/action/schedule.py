"""What a constant DDH fit would measure on the published observation dates."""

from functools import lru_cache
import json
import numpy as np
from . import tracks as t, weighting, channels, graphic, covariance as c, beam

OUTPUT = t.HERE / "schedule.json"
N = 16
SPAN = (57405.0, 60758.0)


def scaled(time):
    low, high = SPAN
    return (2 * time - low - high) / (high - low)


def coefficients(q, n=N):
    x = np.cos(np.pi * (np.arange(n) + 0.5) / n)
    dates = np.mean(SPAN) + x * (SPAN[1] - SPAN[0]) / 2
    v = beam.vary(q, dates)
    co = (
        np.stack([v[k] for k in beam.NAMES], axis=1)
        @ np.linalg.inv(np.polynomial.chebyshev.chebvander(x, n - 1)).T
    )
    return co.reshape(len(co), -1)


def project(nuisance, binary, response, time, sigma, W=None, nold=None):
    # 11 binary parameters from A1 through PBDOT in tracks.UNIT.
    # Four moving terms, each with a separate slow time series.
    basis = np.polynomial.chebyshev.chebvander(scaled(time), N - 1)
    dyn = (response[:, :, None] * basis[:, None, :]).reshape(len(time), -1)
    Y = np.column_stack((nuisance, binary, dyn)) / sigma[:, None]
    if W is not None:
        W(np.ones(nold, bool), Y[:nold])
    X = Y[:, : nuisance.shape[1]]
    X = X[:, np.any(X, axis=0)]
    U, s, _ = np.linalg.svd(X / np.linalg.norm(X, axis=0), full_matrices=False)
    U = U[:, s > 1.0e-11]
    Z = Y[:, nuisance.shape[1] :]
    Z = Z - U @ (U.T @ Z)
    K = Z[:, :11]
    norms = np.linalg.norm(K, axis=0)
    u, d, vt = np.linalg.svd(K / norms, full_matrices=False)
    if d.min() < 1.0e-9:
        raise ValueError("unidentifiable orbit")
    P = (vt.T / d) @ u.T / norms[:, None]
    cov = P @ P.T
    i, j = 6, 7
    slope = -cov[i, j] / cov[j, j]
    # Cross-check the omitted-parameter formula against an actual reduced fit.
    B = np.delete(K, j, axis=1)
    scale = np.linalg.norm(B, axis=0)
    H = np.linalg.lstsq(B / scale, Z, rcond=1e-12)[0] / scale[:, None]
    np.testing.assert_allclose(H[i], (P[i] + slope * P[j]) @ Z, atol=1.0e-7, rtol=0.0)
    return dict(
        n=len(Z),
        slope=float(slope),
        fixed=float(np.sqrt(cov[i, i] - slope**2 * cov[j, j])),
        free=float(np.sqrt(cov[i, i])),
        theta=float(np.sqrt(cov[j, j])),
        bias=((P @ K - np.eye(11))[[i, j]]).tolist(),
        effect=(P @ Z[:, 11:]).tolist(),
    )


def inputs(a, grid, data):
    n = len(a["mjd"])
    times = grid["times"]
    binary = grid["design"]
    response = np.column_stack((grid["response"].T * 1.0e-6, binary[:, :2]))
    base, obs, old, _ = t.arrays(a)
    out = {
        "early": project(
            np.column_stack((base, obs[:, :2])),
            obs[:, 2:],
            old.T,
            a["mjd"],
            a["sigma"] * a["weights"],
        )
    }
    a = weighting.table(a)
    W = c.noise({k: c.calibration(a, k) for k in "LS"}, 1, None)
    parts = [data[k] for k in ("meerL", "meerS", "laterGBT")]
    ids = np.r_[np.zeros(n, int), np.repeat([1, 2, 3], [len(x) for x in parts])]
    unique = np.r_[
        np.ones(n, bool),
        np.concatenate(
            [np.isin(np.arange(len(z)), graphic.distinct(z)) for z in parts]
        ),
    ]
    s = np.r_[
        a["sigma"] * a["weights"], np.concatenate([x[:, 2] * 1.0e-6 for x in parts])
    ]
    # First six years carry actual channel frequencies. No frequencies
    # are assigned to the later points. Profile radio drift by band.
    sec = (times - channels.EPOCH) / 365.25
    earth = 2 * np.pi * sec
    sky = np.column_stack(
        (np.sin(earth), np.cos(earth), sec * np.sin(earth), sec * np.cos(earth))
    )
    dm = a["d"][:, list(a["names"]).index("DM")]
    groups = np.column_stack(
        [(a["group"] == g).astype(float) for g in np.unique(a["group"])]
    )
    col = next(x for name, x, _ in channels.settings(a) if name == "offset")
    radio = np.column_stack((dm, col, dm * sec[:n], dm * sec[:n] ** 2))
    names = [
        "nominal",
        "unique",
        "shared",
        "unique_shared",
        "linear",
        "trend",
        "session",
        "only_old",
        "later_only",
        "no_S",
        "no_L",
        "no_GBT",
    ]
    for name in names:
        mask = unique.copy() if name.startswith("unique") else np.ones(len(times), bool)
        if name.startswith("no_"):
            mask &= ids != {"no_S": 2, "no_L": 1, "no_GBT": 3}[name]
        if name == "only_old":
            mask &= ids == 0
        if name == "later_only":
            mask &= ids != 0
        high = 2 if name == "linear" else 5
        nuisance = [
            sky,
            np.column_stack([sec**k for k in range(1, high + 1)]),
            np.pad(np.column_stack((groups, radio)), ((0, len(times) - n), (0, 0))),
        ]
        for idx in (1, 2, 3):
            indicator = ids == idx
            nuisance.append(indicator[:, None])
            if name == "trend":
                nuisance.append(indicator[:, None] * np.column_stack((sec, sec**2)))
            if name == "session":
                for visit in c.o.clusters(
                    dict(mjd=times), np.flatnonzero(indicator), 3600
                ):
                    x = np.zeros(len(times))
                    x[visit] = 1
                    nuisance.append(x[:, None])
        X = np.column_stack(nuisance)
        out[name] = project(
            X[mask],
            binary[mask],
            response[mask],
            times[mask],
            s[mask],
            W if name.endswith("shared") else None,
            n,
        )
    return out


@lru_cache(maxsize=1)
def load():
    return json.loads(OUTPUT.read_bytes())


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as a, np.load(
        t.BUILD / "ddgrid.npz"
    ) as d, np.load(graphic.CACHE) as g:
        out = inputs(dict(a), dict(d), dict(g))
    for k, r in out.items():
        print(k, r["n"], *[round(r[m], 5) for m in ("slope", "fixed", "free", "theta")])
    if OUTPUT.exists():
        assert set(out) == set(load())
        for k, r in out.items():
            for m, v in r.items():
                np.testing.assert_allclose(load()[k][m], v, atol=1.0e-7)
    else:
        OUTPUT.write_text(json.dumps(out, indent=2) + "\n")
