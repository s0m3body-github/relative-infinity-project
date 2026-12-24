"""Paired Green Bank backend observations and dispersion within one integration."""

from functools import lru_cache
import json
import numpy as np
from . import tracks as t, channels as c

OUTPUT = t.HERE / "paired.npz"
RECORD = t.HERE / "overlap.json"


def clusters(a, ids, seconds):
    j = ids[np.argsort(a["mjd"][ids])]
    if not len(j):
        return []
    return np.split(j, 1 + np.flatnonzero(np.diff(a["mjd"][j]) * 86400 > seconds))


def pairs(a, seconds, band=None):
    g = a["group"]
    left, right = [], []
    for b in ("L", "S") if band is None else [band]:
        u, v = [g == f"GBT_{b}BAND_{k}" for k in ("GUPPI", "VEGAS")]
        for j in clusters(a, np.flatnonzero(u | v), seconds):
            if np.any(u[j]) and np.any(v[j]):
                left.append(j[u[j]])
                right.append(j[v[j]])
    return left, right


def contrast(X, sigma, bins):
    def total(x):
        return np.bincount(bins, weights=x)[bins]

    w = 1 / sigma**2
    mean = np.column_stack([total(w * y) / total(w) for y in X.T])
    return (X - mean) / sigma[:, None]


def dispersion(a, backend, band):
    group = a["group"]
    dm = a["d"][:, list(a["names"]).index("DM")]
    spin, derivs = c.variations(a)
    out = []
    seconds = 1
    for g in np.unique(group):
        if not (
            g.endswith(backend) and band in g and g.startswith("GBT_") and "BAND" in g
        ):
            continue
        chunks = [
            z for z in clusters(a, np.flatnonzero(group == g), seconds) if len(z) > 1
        ]
        j = np.concatenate(chunks)
        bins = np.repeat(np.arange(len(chunks)), list(map(len, chunks)))
        s = a["sigma"][j] * a["weights"][j]
        x = contrast(np.column_stack((dm, derivs, a["y"]))[j], s, bins)
        # One constant DM per instrument, fitted in the channel differences.
        z = x[:, 0]
        x = x[:, 1:] - np.outer(z, z @ x[:, 1:] / (z @ z))
        out.append((j, x, bins))
    j = np.concatenate([q[0] for q in out])
    X = np.vstack([q[1] for q in out])
    d, y = X[:, :-1], X[:, -1]
    inv = np.linalg.inv(d.T @ d)
    fit = inv @ (d.T @ y)
    r = y - d @ fit
    # Sandwich sensitivity with one score per group of visits less than 12h apart.
    ids = clusters(dict(mjd=a["mjd"][j]), np.arange(len(j)), 43200)
    B = np.array([inv @ (d[i].T @ r[i]) for i in ids])
    return dict(
        n=len(j),
        exposures=sum(1 + int(max(q[2])) for q in out),
        sessions=len(ids),
        fitted=fit.tolist(),
        formal=np.sqrt(np.diag(inv)).tolist(),
        clustered=np.linalg.norm(B, axis=0).tolist(),
        zero=float(y @ y),
        printed=float(np.sum((y - d @ c.DM) ** 2)),
        free=float(r @ r),
    )


def audit(a):
    s = a["sigma"] * a["weights"]
    X = a["d"] / s[:, None]
    y = a["y"] / s
    q, _ = np.linalg.qr(X / np.linalg.norm(X, axis=0))
    resid = y - q @ (q.T @ y)
    np.testing.assert_allclose(
        resid @ resid, t.archive.PROFILES["main"]["chi"][1], atol=1e-6, rtol=0
    )

    def summarize(band):
        gu, ve = pairs(a, 1, band)

        def zscore(j):
            return resid[j] @ (1 / s[j]) / np.linalg.norm(1 / s[j])

        x, y = np.array([[zscore(j) for j in g] for g in (gu, ve)])
        mj = np.array([np.mean(a["mjd"][j]) for j in gu])
        blocks = clusters(dict(mjd=mj), np.arange(len(mj)), 43200)

        def demean(x):
            z = x.copy()
            for j in blocks:
                z[j] -= np.mean(x[j])
            return z

        def corr(x, y):
            return float(np.corrcoef(x, y)[0, 1])

        return dict(
            n=len(x),
            sessions=len(blocks),
            guppi=sum(map(len, gu)),
            vegas=sum(map(len, ve)),
            correlation=corr(x, y),
            within=corr(demean(x), demean(y)),
            next=corr(
                np.concatenate([x[j[:-1]] for j in blocks]),
                np.concatenate([y[j[1:]] for j in blocks]),
            ),
        )

    return dict(
        correlation={k: summarize(k) for k in ("L", "S")},
        contrasts={
            k + "/" + b: dispersion(a, k, b)
            for k in ("GUPPI", "VEGAS", "")
            for b in ("LBAND", "SBAND", "")
        },
    )


def variants(a):
    for seconds in (1, 3600):
        gu, ve = [np.concatenate(g) for g in pairs(a, seconds)]
        for label, j in (("guppi", ve), ("vegas", gu)):
            keep = np.ones(len(a["mjd"]), bool)
            keep[j] = False
            yield label + str(seconds), keep, None
        scale = np.ones(len(a["mjd"]))
        scale[gu] = scale[ve] = np.sqrt(2)
        yield "half" + str(seconds), None, scale


@lru_cache(maxsize=1)
def load():
    groups = {}
    with np.load(OUTPUT) as z:
        for label in z.files:
            key, case = label.split("/")
            groups.setdefault(key, {})[case] = z[label]
    return groups


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    result = audit(a)
    print(result)
    compressed = {}
    for name, keep, scale in variants(a):
        print(name)
        for k, r in t.compress(a, keep=keep, scale=scale).items():
            compressed[name + "/" + k] = r
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            assert set(z.files) == set(compressed)
            for k, r in compressed.items():
                np.testing.assert_allclose(r.T @ r, z[k].T @ z[k], atol=1e-6, rtol=1e-6)
        for section, records in json.loads(RECORD.read_bytes()).items():
            for case, row in records.items():
                for k, v in row.items():
                    np.testing.assert_allclose(result[section][case][k], v, atol=1e-7)
    else:
        np.savez_compressed(OUTPUT, **compressed)
        RECORD.write_text(json.dumps(result, indent=2) + "\n")
