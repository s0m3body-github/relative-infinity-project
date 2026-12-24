"""Time-dependent binary delays in the DD timing convention."""

import numpy as np


def responses(om, nu, e):
    return np.sin(om + nu) + e * np.sin(om), np.cos(om + nu) + e * np.cos(om)


from . import eccentric as e, epochs
from .eccentric import o

DAY = 86400.0
YEAR = 365.25 * DAY
X = 2.2378066
ECC = 0.605817
MID = e.EPOCHS["middle"]
T0 = e.EPOCHS["reference"]
P = epochs.P * DAY
SPAN = (57405.0, 59594.0)
ORDER = 12
NAMES = ("A", "B", "x", "e")


def example(k):
    trial = e.grid(k, 5)
    trial = {
        key: v[-1:] if isinstance(v, np.ndarray) else v for key, v in trial.items()
    }
    trial["zeta"][:] = 0.905
    return e.solve(trial, "alternate", lambda m: 1.425 + 0 * m)


def vary(q, dates):
    """Changes relative to the common projected orbit at MID. Delays in us, e in ppm."""
    dt = (np.array(dates)[None, :] - MID) * DAY
    inc, delta, phase = np.radians([q[k] for k in ("inclination", "delta", "phase")])
    si, ci, cd, sd = np.sin(inc), np.cos(inc), np.cos(delta), np.sin(delta)
    omega = np.radians(q["spin"]) / YEAR
    x = np.broadcast_to(q.get("projected", X), omega.shape)
    period = q.get("period", P)
    ecc = q.get("eccentricity", ECC) / (1 + q["eps"] * 1e-6)
    d = 1 - ecc**2
    t = (q["a"] + q["b"]) * o.SUN
    beta = (t * 2 * np.pi / period) ** (1 / 3)
    eta = q["a"] * q["b"] / (q["a"] + q["b"]) ** 2
    L = eta * t**2 * float(o.C**5) * np.sqrt(d) / (o.G * beta)
    nu = q.get("spin_calibration", (e.NU, e.NUDOT))[0]
    ratio = 2 * np.pi * nu * q["i38"] * 1e38 / L

    def project(phi):
        cl = (ci * cd)[:, None] - (si * sd)[:, None] * np.cos(phi)
        weight = (
            1e6
            * x[:, None]
            / ((nu * period * si * np.sqrt(d))[:, None] * (1 - cl**2))
        )
        A = weight * (cd[:, None] - cl * ci[:, None]) / si[:, None]
        B = -weight * (ci * sd)[:, None] * np.sin(phi)
        return cl, A, B

    base, A0, B0 = project(phase[:, None])
    cl, A, B = project(phase[:, None] + omega[:, None] * dt)
    if np.max(abs(A0[:, 0] / x - q["eps"])) > 1e-8:
        raise ValueError("aberration reference")
    # First variation of total angular momentum along the sightline.
    xlt = 1e6 * (x * ci * ratio / si**2)[:, None] * (cl - base)
    at_ref = phase + omega * (T0 - MID) * DAY
    dx = x * ci * ratio * sd / si * omega * np.sin(at_ref)
    xgw = (2 / 3) * x * q["quad"] * 1e-15 / period
    egw = (
        (19 / 18)
        * ecc
        * d
        * (1 + 121 * ecc**2 / 304)
        / (1 + 73 * ecc**2 / 24 + 37 * ecc**4 / 96)
        * q["quad"]
        * 1e-15
        / period
    )
    return dict(
        A=A - A0,
        B=B - B0,
        x=xlt + 1e6 * xgw[:, None] * dt,
        e=1e6 * egw[:, None] * dt,
        xlt=dx,
        xgw=xgw,
        egw=egw,
    )


def scaled(date):
    a, b = SPAN
    return (2 * date - a - b) / (b - a)


def nodes(n):
    a, b = SPAN
    return (a + b) / 2 + (b - a) / 2 * np.cos(np.pi * (np.arange(n) + 0.5) / n)


def coefficients(q, n=ORDER, control=False):
    dates = nodes(n)
    v = vary(q, dates)
    basis = np.polynomial.chebyshev.chebvander(scaled(dates), n - 1)
    co = np.stack([v[k] for k in NAMES], axis=1) @ np.linalg.inv(basis).T
    if control:
        return co, v
    return co


SAMPLES = 17
ORDERS = (4, 6, 8, 12)


def rates(q):
    v = vary(q, [T0 - 1, T0 + 1])
    gp = np.diff(v["A"], axis=1)[:, 0] * 1e9 / (2 * DAY)
    return dict(
        xlt=v["xlt"] * 1e15,
        xgw=v["xgw"] * 1e15,
        egw=v["egw"] * 1e15,
        xgp=gp,
        egp=gp * ECC / X,
    )


def table_rates(k):
    p = e.grid(k, 3)
    p = {key: v[-1:] if isinstance(v, np.ndarray) else v for key, v in p.items()}
    p["zeta"][:] = np.tan(np.radians(85.3) / 2)
    q = e.solve(p, "reference", lambda m: 1.3 + 0 * m)
    return {k: float(v[0]) for k, v in rates(q).items()}


def score(q):
    # Independent grid in date, with both endpoints and the spin reference.
    dates = np.r_[np.linspace(*SPAN, 1025), T0, MID]
    ref = vary(q, dates)
    data = np.stack([ref[k] for k in NAMES], axis=1)
    errors = {}
    for n in ORDERS:
        predicted = (
            coefficients(q, n)
            @ np.polynomial.chebyshev.chebvander(scaled(dates), n - 1).T
        )
        errors[str(n)] = np.max(abs(data - predicted), axis=(0, 2)).tolist()
    r = rates(q)
    r.update(xtot=r["xgw"] + r["xlt"] + r["xgp"], etot=r["egw"] + r["egp"])
    return dict(
        errors=errors,
        peak=np.max(abs(data), axis=(0, 2)).tolist(),
        rates={k: [float(min(v)), float(max(v))] for k, v in r.items()},
    )


def packet(law, shape, radius):
    return epochs.packet(law, shape, radius, steps=SAMPLES, scorer=score)


def collect(packets, kind, steps):
    todo = set(e.stars.GRID)
    cells = {}
    for p, files in packets:
        key = tuple(p[k] for k in ("law", "shape", "radius"))
        r = files[kind + ".json"]
        if (
            key not in todo
            or list(key) != r["key"]
            or r["size"] != 32768
            or r["steps"] != steps
            or set(r["models"]) != set(epochs.KEYS)
        ):
            raise ValueError("unexpected inputs")
        todo.remove(key)
        cells[key] = r
    if todo:
        raise ValueError("incomplete star grid")
    return [cells[k]["models"] for k in e.stars.GRID]


def reduce(packets):
    cells = collect(packets, "beam", SAMPLES)

    def summary(rows):
        return dict(
            errors={
                str(n): np.max([v["errors"][str(n)] for v in rows], axis=0).tolist()
                for n in ORDERS
            },
            peak=np.max([v["peak"] for v in rows], axis=0).tolist(),
            rates={
                k: e.extent([v["rates"][k] for v in rows]) for k in rows[0]["rates"]
            },
        )

    return dict(
        aggregate=summary([r for c in cells for r in c.values()]),
        models={name: summary([c[name] for c in cells]) for name in epochs.KEYS},
        paper={str(k): table_rates(k) for k in e.ANGLES},
    )


def dispatch(kind, trial, evaluate):
    import sys
    from rip_queue.science import evidence, verdict

    action, *args = sys.argv[1:]
    if action == "trial":
        evidence(kind, trial(args[0], args[1], int(args[2])))
    elif action == "reduce":
        from rip_queue.parallel_reductions import parents

        packets, hashes = parents("action-" + kind)
        evidence("readings", dict(evaluate(packets), inputs=hashes))
    else:
        raise ValueError(action)
    verdict("diagnostic")


if __name__ == "__main__":
    dispatch("beam", packet, reduce)
