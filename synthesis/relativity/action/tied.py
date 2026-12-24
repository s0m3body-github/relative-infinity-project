"""Confront archived J1757 pulse phases with an orbit set by the later timing fit."""

import numpy as np
from . import tracks as t, beam, epochs, singha

STEPS = 513
LIMIT = 22.362032494826934
LIMIT5 = 11.070497693516351
LIMIT11 = 19.67513757268249
DISTANCES = (8.5, 13.85)


def later(q):
    g, z = q["gamma"], q["observed"]
    return (
        (abs(q["h3"] - 4.97) <= 0.24)
        & (abs(g - 3593.1) <= 6.6)
        & (abs(z - 5) <= 4.6)
        & (singha.classify(z, g) > 0)
    )


def scores(v):
    r = t.load()["main"]
    off = v.copy()
    off[:, 13:-1] = 0
    beam_only = v.copy()
    beam_only[:, 13 + 2 * beam.ORDER : -1] = 0
    plane_only = v.copy()
    plane_only[:, 13 : 13 + 2 * beam.ORDER] = 0
    z = dict(
        linked=t.stat(v, r),
        released=t.stat(v, r, 8),
        sky_free=t.stat(v, r, 2),
        frozen=t.stat(off, r),
        beam_only=t.stat(beam_only, r),
        plane_only=t.stat(plane_only, r),
    )
    z["worst"] = np.max([t.stat(v, m) for m in t.load().values()], axis=0)
    return z


def score(q):
    keep = later(q)
    co = beam.coefficients(q)
    out = {}
    for d in DISTANCES:
        ext = epochs.sky()[0, round(d * 20)]
        valid = keep & (abs(q["decay"] + ext + 5282) <= 4)
        v = t.inputs(q, ext, co)
        z = scores(v)

        def record(j):
            return dict(
                later=bool(valid[j]),
                zeta=float(q["zeta"][j]),
                delta=float(q["delta"][j]),
                phase=float(q["phase"][j]),
                adjustments=t.displacement(
                    t.calibrate(v[j : j + 1] if j >= 0 else v[-1:], t.load()["main"])[
                        0, :8
                    ],
                    v[j, :8],
                ).tolist(),
                **{k: float(w[j]) for k, w in z.items()}
            )

        def best(k):
            return (
                record(int(np.argmin(np.where(valid, z[k], np.inf))))
                if valid.any()
                else None
            )

        def count(m):
            return int(sum(m[:-1]))

        levels = {"released": LIMIT5, "sky_free": LIMIT11}
        out[str(d)] = dict(
            counts={
                "later": count(valid),
                **{k: count(valid & (w <= levels.get(k, LIMIT))) for k, w in z.items()},
            },
            central=record(len(valid) - 1),
            prior=(
                record(len(valid) - 1 - STEPS + (STEPS - 1) // 4)
                if len(valid) > STEPS
                else None
            ),
            best=best("linked"),
            robust=best("worst"),
        )
    return out


def packet(law, shape, radius):
    return epochs.packet(law, shape, radius, steps=STEPS, scorer=score)


def aggregate(rows):
    counts = {k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]}
    stars = {k: sum(r["counts"][k] > 0 for r in rows) for k in counts}

    def best(k, col):
        return min(
            (
                dict(r[k], star=list(star))
                for star, r in zip(beam.e.stars.GRID, rows)
                if r[k]
            ),
            key=lambda v: v[col],
            default=None,
        )

    return dict(
        counts=counts,
        stars=stars,
        best=best("best", "linked"),
        robust=best("robust", "worst"),
        example=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))],
    )


def reduce(packets):
    cells = beam.collect(packets, "tied", STEPS)
    return dict(
        models={
            k: {str(d): aggregate([r[k][str(d)] for r in cells]) for d in DISTANCES}
            for k in epochs.KEYS
        }
    )


if __name__ == "__main__":
    beam.dispatch("tied", packet, reduce)
