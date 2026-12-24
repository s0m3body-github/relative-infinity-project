"""Lower limit with just the measured proper motion in RA retained."""

import numpy as np
from functools import lru_cache
from rip_queue.progress import report
from . import tracks as t, covariance as c, channels, epochs, beam, tied

RA = 4.4835123554321566 - 4.46
STEPS = 65
OUTPUT = t.HERE / "orders.npz"


def prepare():
    with np.load(t.BUILD / "arrivals.npz") as data:
        a = dict(data)
    blocks = {k: c.calibration(a, k) for k in ("L", "S")}
    W = c.noise(blocks, 1, None)
    spin, dm = channels.variations(a)
    offsets = next(x for k, x, _ in channels.settings(a) if k == "offset")
    out = {}
    for n in range(4):
        extra = np.column_stack([offsets, dm, spin[:, :n]])
        r = t.compress(a, extra=extra, transform=W)["omit3"]
        out[f"F{n+1}"] = r
    for extra, name in [(spin, "spin"), (dm, "dispersion")]:
        out[name] = t.compress(a, extra=extra, transform=W)["omit3"]
    ref = c.load()["combined"]["omit3"]
    np.testing.assert_allclose(
        out["F4"].T @ out["F4"], ref.T @ ref, atol=1e-6, rtol=1e-6
    )
    if OUTPUT.exists():
        with np.load(OUTPUT) as z:
            for k, r in out.items():
                np.testing.assert_allclose(r.T @ r, z[k].T @ z[k], atol=1e-6, rtol=1e-6)
    else:
        np.savez_compressed(OUTPUT, **out)


@lru_cache(maxsize=1)
def operators():
    with np.load(OUTPUT) as z:
        out = dict(z)
    for k in ("measured", "offset", "printed"):
        out[k] = c.load()[k]["omit3"]
    out["independent"] = channels.load()["combined"]["omit3"]
    out["all"] = c.load()["combined"]["main"]
    return out


def bound(values, r):
    inv = np.linalg.inv(r[:13, :13])
    fit = -values @ (inv[0] @ r[:13, 13:])
    error = np.linalg.norm(inv[0])
    residual = values @ r[13:, 13:].T
    bias = np.sum(residual**2, axis=1) - np.sum(r[13:, -1] ** 2)
    gap = np.maximum(0, abs(fit - RA) - 0.08)
    return dict(
        best=(fit - RA) / 0.04,
        lower=bias + (gap / error) ** 2,
        needed=np.maximum(
            0, abs(fit - RA) - error * np.sqrt(np.maximum(0, tied.LIMIT - bias))
        )
        / 0.04,
    )


def score(q):
    co = beam.coefficients(q)
    v = np.column_stack((co[:-1].reshape(len(co) - 1, -1), np.ones(len(co) - 1)))
    out = {}
    for name, r in operators().items():
        result = bound(v, r)
        out[name] = {k: [float(min(b)), float(max(b))] for k, b in result.items()}
        out[name]["rejected"] = int(sum(result["lower"] > tied.LIMIT))
    return out


def packet(law, shape, radius, size=32768, steps=STEPS):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = beam.e.grid(k, steps)
        for name in beam.e.MODELS:
            q = beam.e.solve(p, name, I)
            q.update(projected=p["x"], eccentricity=p["ecc"], period=p["period"])
            models[f"{name}/{k}"] = score(q)
            report(
                9 + len(models),
                29,
                "profile all orbital and timing parameters except sky drift in RA",
            )
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets):
    cells = beam.collect(packets, "motion", STEPS)

    def summary(rows):
        out = {}
        for key in operators():
            bounds = {
                k: [min(v[key][k][0] for v in rows), max(v[key][k][1] for v in rows)]
                for k in ("lower", "best", "needed")
            }
            out[key] = dict(
                **bounds,
                rejected=sum(v[key]["rejected"] for v in rows),
                total=len(rows) * 17 * 9 * STEPS,
            )
        return out

    return dict(
        aggregate=summary([x for cell in cells for x in cell.values()]),
        models={k: summary([row[k] for row in cells]) for k in epochs.KEYS},
    )


if __name__ == "__main__":
    import sys

    if sys.argv[1:] == ["prepare"]:
        prepare()
    else:
        beam.dispatch("motion", packet, reduce)
