"""One angular emission pattern per early orbit. Transfer its power and phases intact."""

import sys
from itertools import product
import numpy as np
from scipy.special import j0, j1
from rip_queue.parallel_reductions import parents
from rip_queue.progress import report
from rip_queue.science import evidence, verdict
from ..motion import radio as m

r, t = m.r, m.t
GRID = [
    (d, a, q, b)
    for d in (0.0, 0.175, 0.35, 0.525, 0.70, 0.875)
    for a in (range(0, 180, 45) if d else (0,))
    for q in (0.0, 0.1, 0.2, 0.3, 0.45, 0.6, 0.8, 1.0)
    if d + q <= 1
    for b in (np.arange(0, 180, 22.5).tolist() if q else (0,))
]
D, A, Q, B = np.array(GRID).T
OPTIONS = {
    "round": (D == 0) & (Q == 0),
    "original": np.isin(D, [0.0, 0.35, 0.70]) & (Q == 0),
    "odd": Q == 0,
    "even": D == 0,
    "mixed": D + Q <= 1,
}
U, V = D * np.cos(np.deg2rad(A)), D * np.sin(np.deg2rad(A))
X, Y = Q * np.cos(np.deg2rad(2 * B)), Q * np.sin(np.deg2rad(2 * B))
COEFF = np.column_stack(
    [np.ones(len(X)), 2 * X, 2 * Y, X * X, Y * Y, 2 * X * Y, U * U, V * V, 2 * U * V]
)


def basis(law, n):
    b, w = r.brightness(law, n)
    k = np.linspace(0, 3.0, 16 * n + 1)
    arg = np.outer(b, k)
    a, c = j0(arg), j1(arg)
    e = np.divide(2 * c, arg, out=np.ones_like(arg), where=arg != 0) - a
    return k, (w @ a, w @ c, w @ e)


def components(a, c, e, phi):
    return np.stack(
        (
            a,
            -e * np.cos(2 * phi),
            -e * np.sin(2 * phi),
            c * np.cos(phi),
            c * np.sin(phi),
        )
    )


def design(y, theta, screen, lib):
    k, table = lib
    x = np.hypot(y.u, y.v) * (2 * np.pi * r.RAD * theta)
    if x.max() > k[-1]:
        raise ValueError("outside transform")
    scatter = r.screen(y, screen)
    arrays = [
        np.stack([np.interp(x, k, row) * scatter for row in src]) for src in table
    ]
    return components(*arrays, np.arctan2(y.v, y.u))


def visibility(rows, params):
    a, x, y, u, v = rows
    d, phi, q, beta = params
    f, p = np.deg2rad([phi, 2 * beta])
    return (
        a
        + q * (np.cos(p) * x + np.sin(p) * y)
        - 1j * d * (np.cos(f) * u + np.sin(f) * v)
    )


def powers(y, rows):
    a, x, b, u, v = rows
    return COEFF @ y.mean(
        np.array([a * a, a * x, a * b, x * x, b * b, x * b, u * u, v * v, u * v])
    )


def fit(y, library, cal):
    best = {}
    indices = {k: np.flatnonzero(mask) for k, mask in OPTIONS.items()}
    for h in range(len(r.PROFILES)):
        losses = t.loss(powers(y, library[:, h]), y.observed).mean(axis=-1)
        for k, ids in indices.items():
            idx = int(ids[losses[ids].argmin()])
            if k not in best or losses[idx] < best[k]["power"]:
                best[k] = dict(profile=h, angular=GRID[idx], power=float(losses[idx]))
    for val in best.values():
        z = visibility(library[:, val["profile"]], val["angular"])
        loss = m.score(y, z, cal, False)
        val.update(
            sign=1 if loss["day"] <= loss["opposite"] else -1,
            closure=min(loss["day"], loss["opposite"]),
            signed_margin=loss["day"] - loss["opposite"],
        )
    return best


def forecast(law, case, n, offset, screen):
    theta = t.stellar(law, case)["theta"] * (1 + offset / 1000)
    lib = basis(law, n)
    y = r.archive(r.TRAIN)
    cal = m.calibration(y)
    chosen = fit(y, design(y, theta, screen / 100, lib), cal)
    report(1, len(m.DAYS) + 1, "power and closure tables")
    forecasts = {}
    for i, key in enumerate(m.DAYS):
        y = r.archive(key)
        cache = {}
        result = {}
        for name, val in chosen.items():
            h = val["profile"]
            if h not in cache:
                sub = lib[0], tuple(g[h : h + 1] for g in lib[1])
                cache[h] = design(y, theta, screen / 100, sub)[:, 0]
            z = visibility(cache[h], val["angular"])
            if val["sign"] < 0:
                z = z.conj()
            table = m.score(
                y,
                z,
                cal,
                key == r.HOLD
                and case == "primary"
                and (n, offset, screen) == t.NOMINAL,
            )
            result[name] = dict(
                table, power=float(t.loss(y.mean(abs(z) ** 2), y.observed).mean())
            )
        forecasts[key] = result
        report(i + 2, len(m.DAYS) + 1, "power and closure tables")
    return dict(
        parameters=dict(law=law, case=case, n=n, offset=offset, screen=screen),
        theta=theta,
        chosen=chosen,
        tables=forecasts,
    )


def reduce(packets):
    fields = ("law", "case", "n", "offset", "screen")
    expected = {
        f
        for l, k in product(m.LAWS, m.c.joint.CASES)
        for f in product([l], [k], m.c.LEVELS, m.c.offsets(k), t.SCREENS)
    }
    results = {}
    for p, files in packets:
        a = files["modes.json"]
        key = tuple(p[k] for k in fields)
        if p != a["parameters"]:
            raise ValueError("settings")
        expected.remove(key)
        results[key] = a
    if expected:
        raise ValueError("incomplete")
    paired = []
    for key, a in sorted(results.items()):
        z = dict(
            a["parameters"],
            choice={k: x["angular"] for k, x in a["chosen"].items()},
            tables={},
        )
        for day, x in a["tables"].items():
            ref = results[("gr", *key[1:])]["tables"][day]
            if len({v["n"] for v in x.values()}) != 1:
                raise ValueError("different coverage")
            z["tables"][day] = {}
            for h, y in x.items():
                z["tables"][day][h] = [
                    y["day"],
                    y["power"],
                    y["day"] - ref[h]["day"],
                    y["power"] - ref[h]["power"],
                    y["day"] - y["opposite"],
                ]
        paired.append(z)
    return dict(
        nominal={l: results[(l, "primary", *t.NOMINAL)] for l in m.LAWS},
        paired=paired,
        columns=[
            "closure",
            "power",
            "closure_minus_gr",
            "power_minus_gr",
            "closure_minus_opposite",
        ],
    )


def main(action, *args):
    if action == "forecast":
        evidence("modes", forecast(*args[:2], *map(int, args[2:])))
    elif action == "score":
        packets, hashes = parents("transfer-modes")
        evidence("comparison", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main(*sys.argv[1:])
