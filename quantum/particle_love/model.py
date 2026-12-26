"""Paired signs and a closed-form fit for two isotropic 3D directions."""
from collections import defaultdict
import csv
import math
from pathlib import Path

import numpy as np

from foundations.local_dynamics.entanglement.connectivity.choice.sampling import pair_estimates

HERE = Path(__file__).parent
Q = np.arange(401) / 400
SIZE = 262144
CHUNK = 8192


def data():
    series = defaultdict(list)
    with (HERE / "tan-figure3.csv").open(newline="") as stream:
        for row in csv.DictReader(stream):
            series[row["series"]].append((int(row["settings"]), float(row["observed"]),
                                          float(row["error"])))
    return {k: (np.array(n), np.array(obs), np.array(err))
            for k, rows in series.items() for n, obs, err in [zip(*sorted(rows))]}


def basis(n):
    """N times the correlation for each q. Angles are pi/(2N)."""
    first, shared = n - 1, n * np.cos(np.pi / (2 * n))
    return first + Q[:, None] * (shared - first)


def bounds(n, obs, err):
    shared = basis(n)[-1]
    return (n - obs - 2 * err) / shared, (n - obs + 2 * err) / shared


def fit(series, split, rho):
    cost = np.zeros_like(Q)
    rows = {}
    for key, (n, obs, err) in series.items():
        use = n <= 5 if split == "short" else np.ones(n.shape, bool)
        index, sigma = n[use], err[use]
        cov = np.outer(sigma, sigma) * rho ** abs(np.subtract.outer(index, index))
        h = basis(n)[:, use]
        y = index - obs[use]
        weighted = np.linalg.solve(cov, h.T).T
        v = np.clip((weighted @ y) / (weighted * h).sum(axis=1), 0., 1.)
        delta = y - v[:, None] * h
        cost += (delta * np.linalg.solve(cov, delta.T).T).sum(axis=1)
        rows[key] = (use, v)

    best = cost.argmin()
    near = Q[cost <= cost[best] + 3.841459]
    result = {}
    for key, (n, obs, err) in series.items():
        use, v = rows[key]
        h = basis(n)

        def score(i):
            delta = n - v[i] * h[i] - obs
            rms = None if use.all() else float(np.mean(delta[~use] ** 2) ** .5)
            return dict(visibility=float(v[i]), signed=delta.tolist(),
                        z=(delta / err).tolist(), hold_rms=rms)

        # The analytic quantum reference is identical to the q=1 endpoint.
        result[key] = dict(n=n.tolist(), training=n[use].tolist(), testing=n[~use].tolist(),
                           mixture=score(best), reference=score(-1), local=score(0),
                           always=score(-1))
    return dict(q=float(Q[best]), range_at_cut=[float(near[0]), float(near[-1])],
                best_cost=float(cost[best]), local_cost=float(cost[0]),
                ref_cost=float(cost[-1]), always_cost=float(cost[-1]), series=result)


def signs(p):
    return np.where(p < 0, -1, 1)


def compare(a, b):
    """Use the SAME pair of candidate directions in both replays."""
    row = np.arange(len(a))
    i, j = abs(a).argmax(1), abs(b).argmax(1)
    x, y = signs(a), signs(b)
    xa, ya, xb, yb = x[row, i], y[row, i], x[row, j], y[row, j]
    return dict(first=x[:, 0] * y[:, 0], independent=xa * yb,
                send_a=xa * ya, send_b=xb * yb, order_delta=xa * ya - xb * yb,
                index_changed=i != j, record_changed=(xa != xb) | (ya != yb),
                a_changed=xa != xb, b_changed=ya != yb,
                a_sender=xa, b_receiver=ya, a_receiver=xb, b_sender=yb)


def local_table(x, y):
    """CHSH control. Each detector chooses from its own projections alone."""
    def own(p):
        return signs(p[np.arange(len(p)), abs(p).argmax(1)])
    u, v = own(x + y), own(x - y)
    return own(x) * (u + v) + own(y) * (u - v)


def block(k):
    rng = np.random.default_rng([20261220, 211, 3, 2, k])
    sums = defaultdict(int)
    for _ in range(SIZE // CHUNK):
        # Azimuth is uniform. The absolute third coordinate exp(-E/2)
        # is uniform on [0,1] for exponential E with mean 2.
        phi = rng.uniform(-np.pi, np.pi, (CHUNK, 2))
        r = np.sqrt(-np.expm1(-rng.exponential(2., size=phi.shape)))
        x, y = r * np.cos(phi), r * np.sin(phi)
        local = local_table(x, y)
        if not (abs(local) == 2).all():
            raise ArithmeticError("Local CHSH control failed")
        sums["local_chsh"] += int(local.sum())
        b = x * math.cos(math.pi / 4) + y * math.sin(math.pi / 4)
        for key, v in compare(x, b).items():
            sums[key] += int(v.sum())
    return sums


def reproduce():
    blocks = [block(k) for k in range(8)]
    stats = {}
    for key in blocks[0]:
        v = np.array([b[key] for b in blocks]) / SIZE
        stats[key] = [float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(blocks)))]
    series = data()
    contrast = {}
    for key, row in series.items():
        lo, hi = bounds(*row)
        contrast[key] = [float(lo.max()), float(hi.min())]
    fits = {f"3/2/{split}/{rho}": fit(series, split, rho)
            for split in ("full", "short") for rho in (0, .5, .9)}
    stats, block_se = pair_estimates(stats, SIZE * len(blocks))
    chsh = stats.pop("local_chsh")
    return dict(fits=fits, trials=SIZE * len(blocks), event=stats,
                local_chsh=chsh, block_se=block_se, contrast=contrast)
