"""Paired exposure log score, conditional on the published timing reduction."""

import numpy as np
import json
from . import covariance as c, tracks as t

OUTPUT = t.HERE / "predict.json"


def residual_basis(times):
    X = np.column_stack([np.ones(len(times)), times - np.mean(times)])
    return np.linalg.qr(X, mode="complete")[0][:, 2:]


def score(a, b, H):
    # Twice the increase of the normal log density of b given a.
    L = np.linalg.cholesky(np.eye(len(b)) - H.T @ H)
    x = np.linalg.solve(L, b - H.T @ a)
    return float(b @ b - x @ x - 2 * np.log(np.diag(L)).sum())


def forecast(a, band):
    blocks, rho, _ = c.calibration(a, band)
    y = a["y"] / (a["sigma"] * a["weights"])
    out = {
        k: np.zeros(len(rho))
        for k in ("full", "short", "half", "low", "high", "reverse", "raw")
    }
    for session, (i, x, h), (j, z, k) in blocks:
        P, Q = residual_basis(x), residual_basis(z)
        u, v = P.T @ y[i], Q.T @ y[j]
        for label, scale, r in [
            ("full", 1, rho[session]),
            ("short", 0.75, rho[session]),
            ("half", 0.5, rho[session]),
            ("low", 1, 0.5),
            ("high", 1, 0.9),
        ]:
            H = r * c.fraction(x, h * scale, z, k * scale)
            out[label][session] += score(u, v, P.T @ H @ Q)
            if label == "full":
                out["raw"][session] += score(y[i], y[j], H)
                # Retain sampling times but reverse the pairing of the second stream.
                out["reverse"][session] += score(u, Q.T @ y[j][::-1], P.T @ H @ Q)
    return {
        k: dict(total=float(v.sum()), positive=int(sum(v > 0)), visits=v.tolist())
        for k, v in out.items()
    }


if __name__ == "__main__":
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    result = {k: forecast(a, k) for k in "LS"}
    for k, r in result.items():
        print(k, {name: (round(v["total"], 1), v["positive"]) for name, v in r.items()})
    if OUTPUT.exists():
        for band, variants in json.loads(OUTPUT.read_bytes()).items():
            for case, row in variants.items():
                for k, v in row.items():
                    np.testing.assert_allclose(result[band][case][k], v, atol=1e-6)
    else:
        OUTPUT.write_text(json.dumps(result, indent=2) + "\n")
