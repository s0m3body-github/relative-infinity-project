"""Retrospective fixed cosine law. Score only the longer chains, including fit error."""
from hashlib import sha256
import json

import numpy as np

from . import model

CORRELATIONS = (0., .5, .9)
PIN = "3dd92b16ea908fed1467e90f43b68edbf7f3c130a7a3baeb218c75d2b5950efc"


def evaluate(n, obs, err, rho):
    n, obs, err = (np.asarray(x) for x in (n, obs, err))
    if (n.ndim != 1 or n.shape != obs.shape or n.shape != err.shape
            or not np.isfinite([n, obs, err]).all() or not (err > 0).all()
            or not 0 <= rho < 1 or not np.array_equal(n[:4], [2, 3, 4, 5])
            or n.size <= 4 or (n != np.floor(n)).any() or (n[1:] <= n[:-1]).any()):
        raise ValueError("Expected distinct increasing chain lengths from 2–5 onward and positive errors")
    h = model.basis(n)[-1]
    y = n - obs
    cov = np.outer(err, err) * rho ** abs(np.subtract.outer(n, n))
    # Generalized least squares for one contrast. Never fit a long-chain value.
    train = n <= 5
    later = ~train
    a = np.linalg.solve(cov[np.ix_(train, train)], h[train])
    a /= h[train] @ a
    v = float(a @ y[train])
    pred = n[later] - h[later]*v
    residual = pred - obs[later]
    # The same estimated contrast affects every test point. Include cross terms
    # when errors on short and long chains are correlated.
    projection = np.column_stack((-np.outer(h[later], a), np.eye(later.sum())))
    score_cov = projection @ cov @ projection.T
    z = np.linalg.solve(np.linalg.cholesky(score_cov), residual)
    return dict(calibration=n[train].tolist(), assessment=n[later].tolist(),
                visibility=v, physical=0 <= v <= 1, prediction=pred.tolist(),
                signed=residual.tolist(), covariance=score_cov.tolist(), chi2=float(z @ z))


def run():
    if sha256((model.HERE / "tan-figure3.csv").read_bytes()).hexdigest() != PIN:
        raise ValueError("Changed ion input")
    series = model.data()
    scores = []
    for rho in CORRELATIONS:
        results = {k: evaluate(*row, rho) for k, row in series.items()}
        scores.append(dict(rho=rho, series=results, physical=all(r["physical"] for r in results.values()),
                           records=sum(len(r["assessment"]) for r in results.values()),
                           chi2=sum(r["chi2"] for r in results.values())))
    return dict(sha256=PIN, mode="retrospective", q=1, independent_series=True, scores=scores)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, indent=2))
