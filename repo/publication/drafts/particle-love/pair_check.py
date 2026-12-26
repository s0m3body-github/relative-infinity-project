"""Separate uniform-height replay of two candidate directions at 45 degrees."""
from collections import Counter
import json
import math

import numpy as np

from foundations.local_dynamics.entanglement.connectivity.choice.sampling import standard_errors

STREAMS = 20
PAIRS = 2_000_000
CHUNK = 100_000
TARGETS = dict(first=.5, independent=.5, send_a=math.sqrt(.5), send_b=math.sqrt(.5),
               order_delta=0.)
REVIEW = dict(first=.500080, independent=.499967, send_a=.707070, send_b=.707209,
              index_changed=.433859, record_changed=.285329)


def stream(i):
    seed = [20261226, 451, i]
    rng = np.random.default_rng(seed)
    sums = Counter()
    for _ in range(PAIRS // CHUNK):
        z = rng.uniform(-1., 1., (CHUNK, 2))
        phi = rng.uniform(0., 2*np.pi, z.shape)
        radius = np.sqrt(1-z*z)
        a = radius * np.cos(phi)
        b = radius * np.cos(phi-np.pi/4)
        ia = np.abs(a[:, 1]) > np.abs(a[:, 0])
        ib = np.abs(b[:, 1]) > np.abs(b[:, 0])
        x = np.where(a < 0, -1, 1)
        y = np.where(b < 0, -1, 1)
        xa, ya = (np.where(ia, sign[:, 1], sign[:, 0]) for sign in (x, y))
        xb, yb = (np.where(ib, sign[:, 1], sign[:, 0]) for sign in (x, y))
        for p, local in ((a, xa), (b, yb)):
            tie = np.abs(p[:, 0]) == np.abs(p[:, 1])
            if ((local != np.sign(p.sum(axis=1))) & ~tie).any():
                raise ArithmeticError("Local sum identity failed")
        left, right = xa*ya, xb*yb
        values = dict(first=x[:, 0]*y[:, 0], independent=xa*yb, send_a=left, send_b=right,
                      order_delta=left-right, index_changed=ia != ib, a_changed=xa != xb,
                      b_changed=ya != yb, record_changed=(xa != xb) | (ya != yb),
                      product_changed=left != right)
        sums.update({k: int(v.sum()) for k, v in values.items()})
    return dict(seed=seed, pairs=PAIRS, sums=dict(sums))


def comparison(means, n, original):
    se = standard_errors(means, n)
    return dict(pairs=n, means=means, se=se,
                change_z={k: (means[k] - original[k][0])/math.hypot(se[k], original[k][1])
                          for k in ("index_changed", "record_changed")})


def combine(rows, original):
    total = Counter()
    if sorted(r["seed"] for r in rows) != [[20261226, 451, i] for i in range(STREAMS)]:
        raise ValueError("Incomplete or duplicate seeds")
    for row in rows:
        if row["pairs"] != PAIRS:
            raise ValueError("Inconsistent sample size")
        total.update(row["sums"])
    n = PAIRS*STREAMS
    trial = comparison({k: v/n for k, v in total.items()}, n, original)
    z = {k: (trial["means"][k]-target)/trial["se"][k] for k, target in TARGETS.items()}
    flags = [k for k, v in {**z, **trial["change_z"]}.items() if abs(v) > 5]
    return dict(fresh=trial, sums=dict(total), target_z=z, flags=flags,
                supplied_rounded=comparison(REVIEW, 40_000_000, original))


if __name__ == "__main__":
    from .model import reproduce
    results = combine([stream(i) for i in range(STREAMS)], reproduce()["event"])
    print(json.dumps(results, allow_nan=False, indent=2))
    if results["flags"]:
        raise SystemExit(1)
