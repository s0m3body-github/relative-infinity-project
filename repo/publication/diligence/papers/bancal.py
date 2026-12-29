"""Bancal et al., arXiv:1110.3795, supplement (4),(5). Axes xyzwabcd."""

import json
from itertools import permutations, product
import numpy as np


def bits(n):
    return product((0, 1), repeat=n)


def born():
    state = np.zeros(16)
    state[[0, 3, 5, 6, 8, 11, 13, 14]] = [
        17 / 60,
        1 / 3,
        -1 / np.sqrt(8),
        1 / 10,
        1 / 4,
        -1 / 2,
        -1 / 3,
        1 / 2,
    ]
    z = np.diag([1, -1])
    x = np.array([[0, 1], [1, 0]])
    h = (z + x) / np.sqrt(2)
    u = np.cos(4 * np.pi / 5) * z - np.sin(4 * np.pi / 5) * x
    devices = [(-u @ x @ u.T, u @ z @ u.T), (h, -x @ h @ x), (z, -x), (-z, -x)]
    p = np.empty((2,) * 8)
    for k in bits(8):
        projector = 1
        for device, s, o in zip(devices, k[:4], k[4:]):
            projector = np.kron(projector, (np.eye(2) + (-1) ** o * device[s]) / 2)
        p[k] = state @ projector @ state
    return p


def score(p):
    # Missing settings zero. Interpretable as S on the specified marginals only.
    total = 0
    for factor, words in [
        (-3, "0--- ---0"),
        (-1, "-0-- -1-- --0- 10-- 11-- -1-1 --00 01-1 10-0 11-0"),
        (1, "0-0- 0--0 -0-1 00-0 00-1 01-0 0-00"),
        (2, "1-0- 1-00"),
        (-2, "--11 0-11"),
    ]:
        for word in words.split():
            table = p[tuple(int(s == "1") for s in word)]
            for k in bits(4):
                total += (
                    factor
                    * table[k]
                    * (-1) ** sum(o for s, o in zip(word, k) if s != "-")
                )
    return total.item() if isinstance(total, np.generic) else total


def witness(p):
    terms = (
        "00001000 00100001 00110011 00110100 01001000 01100011 "
        "01110000 01110111 10000010 10001100 11000010 11001100"
    )
    f = p[0, :, :, 0, 0, :, :, 0]
    return (
        sum(p[tuple(map(int, t))] for t in terms.split())
        + f[0, 0].sum()
        - f[0, 0, 0, :].sum()
        - f[0, 0, :, 0].sum()
        + f[0, 0, 0, 0]
        + f[0, 1, 0, 0]
        + f[1, 0, 0, 0]
        - f[1, 1, 0, 0]
    )


def deviation(p):
    # Signed changes at the two receivers. No no-signalling substitution.
    a = p.sum(axis=4)[:, :, 0, 0, 0, 0, 0]
    d = p.sum(axis=7)[0, :, 1, :, 0, 0, 0]
    return float(a[0].sum() - a[1].sum() + d[0, 0] - d[0, 1] - d[1, 0] + d[1, 1])


def geometry(speed=10):
    sites = np.array([[0, 12], [-3, 0], [3, 0], [0, -12]])
    times = [0, 6, 6, 3]

    def distance(i, j):
        return float(np.linalg.norm(sites[i] - sites[j]))

    return dict(
        spacelike=all(
            distance(i, j) > abs(times[i] - times[j])
            for i in range(4)
            for j in range(i)
        ),
        ad_reachable=distance(0, 3) < speed * 3,
        prior=all(
            distance(i, j) < speed * (6 - times[i]) for i in (0, 3) for j in (1, 2)
        ),
        bc_cut=times[1] == times[2] and distance(1, 2) > 0,
        receivers=all(
            bool(np.linalg.norm(sites[i] - [0, y]) < 12 - times[i]) == (i != sender)
            for sender, y in [(0, -5), (3, 5)]
            for i in range(4)
        ),
    )


def signal(p):
    out = {}
    for i, name in enumerate("ABCD"):
        marginal = p.sum(axis=i + 4)
        pair = np.moveaxis(marginal, i, 0)
        diff = pair[0] - pair[1]
        tv = np.abs(diff).sum(axis=(3, 4, 5)) / 2
        k = np.unravel_index(tv.argmax(), tv.shape)
        event = diff[k] > 0
        pr = [float(t[k][event].sum()) for t in pair]
        out[name] = dict(
            tv=float(tv[k]),
            settings=list(map(int, k)),
            probabilities=pr,
            event=["".join(map(str, o)) for o in bits(3) if event[o]],
            event_gap=pr[0] - pr[1],
        )
    out["maximum"] = max(v["tv"] for v in out.values())
    return out


def orders(q):
    errors = []
    for order in permutations(range(4)):
        joint = np.ones_like(q)
        for last, i in enumerate(order):
            # Prefix marginal. Check that the unchosen settings can be set to zero.
            rest = order[last + 1 :]
            key = tuple(0 if k in rest else slice(None) for k in range(4))
            num = q.sum(axis=tuple(4 + j for j in rest), keepdims=True)
            num = num[key].reshape(
                tuple(1 if j in rest else 2 for j in range(4)) + num.shape[4:]
            )
            den = num.sum(axis=4 + i, keepdims=True)
            joint *= np.divide(num, den, out=np.zeros_like(num), where=den > 0)
        errors.append(float(np.abs(q - joint).max()))
    return dict(orders=len(errors), error=max(errors))


def disconnected(q):
    abd, acd = q.sum(axis=6, keepdims=True), q.sum(axis=5, keepdims=True)
    ad = abd.sum(axis=5, keepdims=True)
    return np.divide(abd * acd, ad, out=np.zeros_like(q), where=ad > 0)


def diagnostics(p, q):
    err = [
        abs(witness(p) - witness(q) - deviation(p)),
        max(0.0, -p.min()),
        abs(p.sum(axis=(4, 5, 6, 7)) - 1).max(),
    ]
    err.extend(abs((p - q).sum(axis=i)).max() for i in (5, 6))
    single = max(
        np.ptp(
            p.sum(axis=tuple(j + 4 for j in range(4) if j != i)),
            axis=tuple(j for j in range(4) if j != i),
        ).max()
        for i in range(4)
    )
    return dict(
        **signal(p),
        I=witness(p),
        error=float(max(err)),
        single=float(single),
        signed_sum=deviation(p)
    )


def controls():
    results = []
    for t in bits(8):
        p = np.zeros((2,) * 8)
        for k in bits(4):
            p[k + tuple(t[2 * i + j] for i, j in enumerate(k))] = 1
        results.append((score(p), witness(p)))
    checks = []
    for x, y, z, w, a, d in bits(6):
        p = np.zeros((2,) * 8)
        p[x, y, z, w, a, :, :, d] = [[1, -1], [-1, 1]]
        checks.append(abs(witness(p) - deviation(p)))
    ch = [1 - u - v + u * v + u * j + i * v - i * j for u, i, v, j in bits(4)]
    return dict(
        maximum=max(s for s, _ in results),
        minimum_I=min(v for _, v in results),
        minimum_CH=min(ch),
        maximum_identity_error=max(abs(s + 8 * v - 7) for s, v in results),
        directions=len(checks),
        direction_error=max(checks),
    )


# Contrast order is BCD settings yzw followed by ABC settings xyz.
FORCED = (0, 4, 8 + 1, 8 + 3)


def best(q, return_basis=False, *, quiet=None, hide_pair=False):
    """Minimise worst triple TV. Optional constraints cap other contrasts or hide BC."""
    from scipy.optimize import linprog

    m = np.zeros((2,) * 8 + (257,))
    for j, (x, w, a, d, u, v, r, s) in enumerate(bits(8)):
        for y, z in bits(2):
            m[x, y, z, w, a, (u, v)[y], (r, s)[z], d, j] = 1
    # Match the entire two sets of triple marginals, redundant rows included.
    eq = np.vstack([m.sum(axis=i).reshape(-1, 257) for i in (5, 6)])
    rhs = np.concatenate([q.sum(axis=i).ravel() for i in (5, 6)])
    bound = []
    for i in (0, 3):
        triple = m.sum(axis=i + 4)
        delta = np.take(triple, 0, axis=i) - np.take(triple, 1, axis=i)
        for k in bits(3):
            # For each spectator outcome the BC change is a checkerboard.
            pair = delta[k][0, 0, :, :] if i == 0 else delta[k][:, 0, 0, :]
            ratio = 1
            if quiet is not None and len(bound) // 4 not in FORCED:
                ratio = quiet[0] / quiet[1]
            for signs in product((-2, 2), repeat=2):
                row = np.array(signs) @ pair
                # Equal signs sum over the spectator and bound the BC pair.
                row[-1] = 0 if hide_pair and signs[0] == signs[1] else -ratio
                bound.append(row)
    cost = np.eye(1, 257, 256)[0]
    ub = np.array(bound)
    s = linprog(
        cost,
        A_ub=ub,
        b_ub=np.zeros(len(ub)),
        A_eq=eq,
        b_eq=rhs,
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-10,
            "dual_feasibility_tolerance": 1e-10,
        },
    )
    if not s.success:
        raise ArithmeticError(s.message)
    if return_basis:
        basis = dict(
            columns=np.where(s.x[:-1] > 1e-10)[0].tolist(),
            faces=np.where(abs(ub @ s.x) < 1e-10)[0].tolist(),
        )
        if quiet is not None:
            basis["quiet"] = list(quiet)
        if hide_pair:
            basis["hide_pair"] = True
        return basis
    y, z = s.eqlin.marginals, s.ineqlin.marginals
    err = max(
        abs(eq @ s.x - rhs).max(),
        (ub @ s.x).max(),
        -s.x.min(),
        (eq.T @ y + ub.T @ z - cost).max(),
        z.max(),
        abs(rhs @ y - s.fun),
    )
    return m @ s.x, dict(
        objective=float(s.fun), residual=float(err), dual=float(rhs @ y)
    )


PARTS = ["born", "orders", "controls", "product", "optimised"]


def evaluate(part):
    q = born()
    if part == "born":
        value = score(q)
        return dict(
            S=value,
            I=witness(q),
            floor=(value - 7) / 16,
            maximum=signal(q)["maximum"],
            white_noise_threshold=7 / value,
            geometry=geometry(),
        )
    if part == "orders":
        return orders(q)
    if part == "controls":
        return controls()
    if part == "product":
        return diagnostics(disconnected(q), q)
    if part == "optimised":
        p, solver = best(q)
        return dict(**diagnostics(p, q), solver=solver)
    raise ValueError(part)


if __name__ == "__main__":
    print(json.dumps({key: evaluate(key) for key in PARTS}, indent=2, sort_keys=True))
