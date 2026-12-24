"""One constant apparent period derivative over the last 8200 complete orbits."""

from functools import lru_cache
from itertools import product
import sys
import numpy as np
from rip_queue.progress import report
from . import eccentric as e, singha
from .eccentric import records, o, stars

P = 0.183537823671
DAYS = 1505.010186723
N = 8200
STEPS = 513
KEYS = [f"{m}/{k}" for m in e.MODELS for k in e.ANGLES]
MARKERS = ("NE2001", "NE2025", "YMW16")


def signed(rate):
    # Evaluate P(-N) and T(-N) relative to Cameron et al. Table 4.
    z = -N * rate * 1e-15
    span = N * P * (1 + z / 2 + z * z / 6)
    return dict(
        rate=(rate + 5282) / 2,
        prior_rate=(rate + 5294) / 5,
        prior_period=(-7.955e-9 + P * np.expm1(z)) / 4e-12,
        prior_epoch=(DAYS - span) / 14e-9,
        prior_longitude=(42.70881 - 10.364986 * span / 365.25) / 0.00006,
        prior_advance=(10.364986 - 10.36497) / 0.00002,
    )


@lru_cache(maxsize=1)
def sky():
    table = np.array(records.table("galaxy.csv"))
    np.testing.assert_allclose(table[:, 0], np.arange(401) / 20)
    extra = np.array(
        [
            [
                np.interp(records.sightline()["markers"][name]["kpc"], table[:, 0], x)
                for x in table.T
            ]
            for name in MARKERS
        ]
    )
    rows = np.vstack((table, extra))
    motion = [(-4.46, -2.8), *product((-4.54, -4.38), (-4, -1.6))]
    return np.array(
        [
            [records.kinematic(r, v, m) for r in rows]
            for v, m in product((0, 3, 4), motion)
        ]
    )


def compatible(intrinsic, x):
    # The two rate bands overlap on [-5286,-5284]. All epoch checks
    # are monotone in this interval. Verify both endpoints before using it.
    if any(abs(v) > 2 for r in (-5286, -5284) for v in signed(r).values()):
        raise ValueError("period or phase cuts the common interval")
    a = np.sort(intrinsic)
    return np.searchsorted(a, -5284 - x, side="right") > np.searchsorted(a, -5286 - x)


def segments(valid):
    changes = np.diff(np.r_[0, valid, 0])
    return [
        [int(i) / 20, (int(j) - 1) / 20]
        for i, j in zip(
            np.flatnonzero(changes > 0), np.flatnonzero(changes < 0), strict=True
        )
    ]


def score(q):
    seen = q["observed"]
    good = (
        (abs(q["h3"] - 4.97) <= 0.24)
        & (abs(q["gamma"] - 3593.1) <= 6.6)
        & (abs(seen - 5) <= 4.6)
    )
    good &= (
        (abs(q["h3"] - 5.10) <= 0.36)
        & (abs(q["zeta"] - 0.905) <= 0.018)
        & (abs(seen) < 24)
    )
    good &= singha.classify(seen, q["gamma"]) > 0
    dec = q["decay"]
    hit = compatible(dec[good], sky())
    # Last spin pair is the central geometry. Keep both published zeta centers.
    steps = (len(good) - 1) // 9
    idx = -1 - steps + (steps - 1) // 4
    if abs(q["zeta"][idx] - 0.905) > 1e-12:
        raise ValueError("prior center")

    def pack(a):
        return np.packbits(a).tobytes().hex()

    return dict(
        accepted=int(sum(good)),
        central=bool(good[-1]),
        prior=bool(good[idx]),
        prior_points=pack(compatible(dec[idx : idx + 1][good[idx : idx + 1]], sky())),
        earlier={k: float(v[idx]) for k, v in q.items()},
        points=pack(hit),
        central_points=pack(compatible(dec[-1:][good[-1:]], sky())),
        nominal={k: float(v[-1]) for k, v in q.items()},
    )


def stellar_table(law, shape, radius, size=32768):
    rad = radius * 100.0
    mass = np.linspace(1.31, 1.37, 9)
    values = []
    for j, m in enumerate(mass):
        t = float(m) * o.SUN
        w = o.rotation.profile(t * o.C / rad, shape, law, size)
        values.append(w["inertia"] * t * o.C**3 / o.G * rad**2 / 1e38)
        report(j + 1, 29, "stellar states and time transfer")
    table = np.polynomial.Chebyshev.fit(mass[::2], values[::2], 4)
    check = float(max(abs(table(mass[1::2]) - values[1::2])))
    if check > 2e-8:
        raise ArithmeticError("inertia interpolation")

    def inertia(m):
        if min(m) < mass[0] or max(m) > mass[-1]:
            raise ValueError("mass range")
        return table(m)

    return inertia, check


def packet(law, shape, radius, size=32768, steps=STEPS, scorer=score):
    inertia, check = stellar_table(law, shape, radius, size)
    models = {}
    for k in e.ANGLES:
        p = e.grid(k, steps)
        p = {
            key: v[-9 * steps - 1 :] if isinstance(v, np.ndarray) else v
            for key, v in p.items()
        }
        for name in e.MODELS:
            models[f"{name}/{k}"] = scorer(e.solve(p, name, inertia))
            report(9 + len(models), 29, "stellar states and time transfer")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=check
    )


def reduce(packets):
    todo = set(stars.GRID)
    cells = {}
    for p, files in packets:
        key = tuple(p[k] for k in ("law", "shape", "radius"))
        r = files["epochs.json"]
        if (
            key not in todo
            or list(key) != r["key"]
            or r["size"] != 32768
            or r["steps"] != STEPS
            or set(r["models"]) != set(KEYS)
        ):
            raise ValueError("inputs")
        todo.remove(key)
        cells[key] = r
    if todo:
        raise ValueError("missing stars")

    def unpack(x):
        return (
            np.unpackbits(np.frombuffer(bytes.fromhex(x), np.uint8), count=15 * 404)
            .reshape(15, 404)
            .astype(bool)
        )

    def summary(rows, key):
        h = np.stack([unpack(v[key]) for v in rows])
        return dict(
            stars=int(np.sum(h.any(axis=(1, 2)))),
            branches=[segments(a[:401]) for a in h.any(axis=0)],
            primary=segments(h[:, 0, :401].any(axis=0)),
            common=segments(h[:, 0, :401].all(axis=0)),
            markers={
                n: [int(w.sum()) for w in h[:, :, -3 + i].T]
                for i, n in enumerate(MARKERS)
            },
        )

    summaries = {}
    for key in KEYS:
        rows = [cells[k]["models"][key] for k in stars.GRID]
        v = cells["stress", "smooth", 120]["models"][key]
        z = v["earlier"]
        demo = {
            str(d): signed(float(z["decay"] + sky()[0, round(20 * d)]))
            for d in (8.5, 13.85)
        }
        summaries[key] = dict(
            variable=summary(rows, "points"),
            fixed=summary(rows, "central_points"),
            nominal=v["nominal"],
            earlier=z,
            prior_accepted=v["prior"],
            prior=summary(rows, "prior_points"),
            accepted=v["central"],
            example=demo,
        )
    return dict(models=summaries, error=max(r["error"] for r in cells.values()))


def main():
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence("epochs", packet(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-epochs")
        evidence("readings", dict(reduce(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    main()
