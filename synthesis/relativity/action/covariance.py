"""Shared sky noise across two digitizers observing one telescope feed."""

import numpy as np
from functools import lru_cache
import json
from . import tracks as t, overlap as o, channels

OUTPUT = t.HERE / "shared.npz"
RECORD = t.HERE / "covariance.json"


def fraction(a, da, b, db):
    a, da = np.array(a)[:, None], np.array(da)[:, None]
    b, db = np.array(b), np.array(db)
    left = np.maximum(a - da / 2, b - db / 2)
    right = np.minimum(a + da / 2, b + db / 2)
    return np.maximum(right - left, 0) / np.sqrt(da * db)


def whiten(H, r):
    if not 0 <= r < 1:
        raise ValueError("unphysical common variance")
    n, m = H.shape
    V = np.eye(n + m)
    V[:n, n:] = r * H
    V[n:, :n] = r * H.T
    return np.linalg.inv(np.linalg.cholesky(V))


def transform(blocks):
    def apply(mask, x):
        reindex = np.cumsum(mask) - 1
        for ids, W in blocks:
            selected = mask[ids]
            if not selected.any():
                continue
            if not selected.all():
                raise ValueError("partial noise block")
            j = reindex[ids]
            x[j] = W @ x[j]

    return apply


def timing(a, ids, band):
    groups = o.clusters(a, ids, 1)
    times = np.array([np.mean(a["mjd"][g]) * 86400 for g in groups])
    gap = np.diff(times)
    if not len(gap):
        raise ValueError("unknown cadence")
    span = np.minimum(
        np.median(gap), np.minimum(np.r_[gap, np.inf], np.r_[np.inf, gap])
    )
    # Assign released channels to the nominal 200 MHz subbands.
    dm = a["d"][:, list(a["names"]).index("DM")]
    freq = np.sqrt(4149 / dm)
    channel = np.rint((freq - (1200 if band == "L" else 1700)) / 200).astype(int)
    out = []
    for h in range(4):
        k = np.array(
            [g[channel[g] == h][0] if np.any(channel[g] == h) else -1 for g in groups]
        )
        live = k >= 0
        out.append((k[live], times[live], span[live]))
    if sorted(np.concatenate([g[0] for g in out])) != sorted(ids):
        raise ValueError("ambiguous channel assignment")
    return out


def calibration(a, band):
    s = a["sigma"] * a["weights"]
    X = a["d"] / s[:, None]
    y = a["y"] / s
    q, _ = np.linalg.qr(X / np.linalg.norm(X, axis=0))
    resid = y - q @ (q.T @ y)
    blocks = []
    differences = []
    direct = []
    for session, (left, right) in enumerate(zip(*o.pairs(a, 3600, band))):
        for g, v in zip(timing(a, left, band), timing(a, right, band)):
            i, x, h = g
            j, z, k = v
            if not len(i) * len(j):
                continue
            blocks.append((session, g, v))
            # Near-coincident, similar duration. Remove constant backend offsets
            # by differencing adjacent matched exposures in each subband.
            ix, jx = np.nonzero(
                (abs(x[:, None] - z) < 1) & (fraction(x, h, z, k) > 0.95)
            )
            match = np.column_stack((resid[i[ix]], resid[j[jx]]))
            direct.extend(match)
            differences.extend((session, pair) for pair in np.diff(match, axis=0))

    def corr(exclude):
        a = np.array([row for session, row in differences if session != exclude])
        return float(np.corrcoef(a.T)[0, 1])

    rho = {j: corr(j) for j, _, _ in blocks}
    return (
        blocks,
        rho,
        dict(
            pairs=len(direct),
            differences=len(differences),
            sessions=len(rho),
            direct=float(np.corrcoef(np.array(direct).T)[0, 1]),
            slope=corr(None),
            range=[min(rho.values()), max(rho.values())],
            informative=len(set(s for s, _ in differences)),
        ),
    )


def noise(inputs, scale, common):
    blocks = []
    for data, rho, _ in inputs.values():
        for session, (i, x, h), (j, z, k) in data:
            H = fraction(x, scale * h, z, scale * k)
            r = rho[session] if common is None else common
            blocks.append((np.r_[i, j], whiten(H, r)))
    return transform(blocks)


@lru_cache(maxsize=1)
def load():
    groups = {}
    with np.load(OUTPUT) as z:
        for label in z.files:
            key, case = label.split("/")
            groups.setdefault(key, {})[case] = z[label]
    return groups


def prepare(a):
    inputs = {k: calibration(a, k) for k in ("L", "S")}
    info = {k: r[2] for k, r in inputs.items()}
    print(info, flush=True)
    extra = {k: (x, y) for k, x, y in channels.settings(a)}
    compressed = {}
    for name, scale, common, profile in [
        ("measured", 1, None, None),
        ("short", 0.75, None, None),
        ("half", 0.5, None, None),
        ("low", 1, 0.5, None),
        ("high", 1, 0.9, None),
        ("offset", 1, None, "offset"),
        ("combined", 1, None, "combined"),
        ("printed", 1, None, "printed"),
    ]:
        apply = noise(inputs, scale, common)
        x, y = extra[profile] if profile else (None, None)
        print(name)
        for k, r in t.compress(a, extra=x, delay=y, transform=apply).items():
            compressed[name + "/" + k] = r
    return compressed, info


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    compressed, info = prepare(a)
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            assert set(z.files) == set(compressed)
            for k, r in compressed.items():
                np.testing.assert_allclose(r.T @ r, z[k].T @ z[k], atol=1e-6, rtol=1e-6)
        for case, row in json.loads(RECORD.read_bytes()).items():
            for k, v in row.items():
                np.testing.assert_allclose(info[case][k], v, atol=1e-7)
    else:
        RECORD.write_text(json.dumps(info, indent=2) + "\n")
        np.savez_compressed(OUTPUT, **compressed)
