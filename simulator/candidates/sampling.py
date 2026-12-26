"""Implementation checks for the same two directions under different link topologies."""
from collections import Counter
import math

import numpy as np

from . import links

SIZE = 250_000
CHUNK = 25_000
STREAMS = 16


def stream(index):
    from foundations.local_dynamics.entanglement.connectivity.choice.events import evaluate

    seed = [20261226, 701, index]
    rng = np.random.default_rng(seed)
    sums, squares = Counter(), Counter()
    flags = []
    for _ in range(SIZE//CHUNK):
        z = rng.uniform(-1., 1., (CHUNK, 2))
        phi = rng.uniform(0., 2*math.pi, z.shape)
        radius = np.sqrt(1-z*z)
        x, y = radius*np.cos(phi), radius*np.sin(phi)
        # B and C measure along x and y. Change only the sender's axis.
        pos, neg = (x+y)/math.sqrt(2), (x-y)/math.sqrt(2)
        def pick(p):
            return np.abs(p[:, 1]) > np.abs(p[:, 0])

        def sign(p, bit):
            return np.where(np.where(bit, p[:, 1], p[:, 0]) < 0, -1, 1)

        i, j, k = pick(pos), pick(neg), pick(x)
        sender = sign(pos, i)
        b1, c1 = sign(x, i), sign(y, i)
        b2, c2 = sign(x, j), sign(y, j)
        same = (b1 == c1).astype(int) - (b2 == c2).astype(int)
        data = dict(local=sender*sign(x, k), shared=sender*b1,
                    reverse=sign(pos, k)*sign(x, k), triple=sender*b1*c1,
                    b_plus=b1, b_minus=b2, c_plus=c1, c_minus=c2, bc_delta=same)
        old = evaluate(pos, x, 0)
        for key, old_key in (("shared", "send_a"), ("reverse", "send_b"), ("local", "independent")):
            if not np.array_equal(data[key], old[old_key]):
                flags.append("original "+old_key)
        # Exercise finite-hop transmission for both directions and both cut states.
        # Apply its two-entry message map to every member of this independent batch.
        for routes, tick, cut, expected in (((), 1, False, "local"), ((1,), 1, False, "shared"),
                                           ((1,), 1, True, "local"), ((1,1), 1, True, "shared"),
                                           ((2,), 1, False, "local"), ((2,), 2, False, "shared"),
                                           ((), 3, False, "shared")):
            messages = [links.deliver(bit, routes, tick, cut) for bit in (0, 1)]
            received = np.where(i, *[k if bit is None else bit for bit in reversed(messages)])
            if not np.array_equal(sender*sign(x, received), data[expected]):
                flags.append(f"delivery {routes} {tick} {cut}")
        for key, v in data.items():
            sums[key] += int(v.sum())
            squares[key] += int((v*v).sum())
    return dict(seed=seed, n=SIZE, sums=dict(sums), squares=dict(squares), flags=flags)


def reduce_streams(rows):
    if (sorted(r["seed"] for r in rows) != [[20261226, 701, i] for i in range(STREAMS)]
            or any(r["n"] != SIZE for r in rows)):
        raise ValueError("Incomplete or duplicated streams")
    targets = dict(local=.5, shared=math.sqrt(.5), reverse=math.sqrt(.5), triple=0.,
                   b_plus=0., b_minus=0., c_plus=0., c_minus=0., bc_delta=math.sqrt(2)-1)
    n = SIZE*STREAMS
    flags = [error for r in rows for error in r["flags"]]
    result = {}
    for key, target in targets.items():
        total = sum(r["sums"][key] for r in rows)
        square = sum(r["squares"][key] for r in rows)
        mean = total/n
        se = math.sqrt((square/n-mean**2)/n)
        if abs(mean-target) > 5*se:
            flags.append(key)
        result[key] = dict(target=target, mean=mean, se=se, sum=total, sum_squares=square)
    return dict(pairs=n, readings=result, flags=flags)


if __name__ == "__main__":
    import json
    result = reduce_streams([stream(i) for i in range(STREAMS)])
    print(json.dumps(result, indent=2, allow_nan=False, sort_keys=True))
    if result["flags"]:
        raise SystemExit(1)
