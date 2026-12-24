"""Paired reductions of the same proposed physical trajectory."""

import numpy as np
from rip_queue.progress import report
from . import tracks as t, beam, epochs, refit as f, tied, channels


def compare(p, name, I, d, steps, load=channels.load):
    v = f.model(p, name, I, np.zeros((len(p["x"]), 8)), d, True)[2]
    u = np.clip(v @ f.operator(d, True), -2, 2)
    q, rate, w = f.model(p, name, I, u, d, True)
    new = tied.later(q) & (abs(rate + 5282) <= 4)
    new[-1] = False
    i = -1 - steps + (steps - 1) // 4
    profiles = dict(historical=t.load(), **load())
    out = {}
    for label, operators in profiles.items():
        scores = np.column_stack([t.stat(w, operators[k]) for k in t.load()])
        main = scores[:, 0]
        worst = scores.max(axis=1)
        released = np.max([t.stat(w, r, 2) for r in operators.values()], axis=0)
        live = new & (main <= tied.LIMIT)
        robust = live & (worst <= tied.LIMIT)
        tests = dict(
            later=new,
            main=live,
            robust=robust,
            sky_free=new & (released <= tied.LIMIT11),
        )
        out[label] = dict(
            counts={k: int(sum(x[:-1])) for k, x in tests.items()},
            cuts=[int(sum(z[:-1])) for z in (live[:, None] & (scores > tied.LIMIT)).T],
            minimum=float(min(worst[new])) if new.any() else None,
            prior=scores[i].tolist(),
            released=float(released[i]),
            center=scores[-1].tolist(),
        )
    return out


STEPS = f.STEPS


def packet(law, shape, radius, size=32768, steps=STEPS, load=channels.load):
    I, error = epochs.stellar_table(law, shape, radius, size)
    models = {}
    for k in beam.e.ANGLES:
        p = f.grid(k, steps)
        for name in beam.e.MODELS:
            models[f"{name}/{k}"] = {
                str(d): compare(p, name, I, d, steps, load) for d in tied.DISTANCES
            }
            report(9 + len(models), 29, "paired timing controls")
    return dict(
        key=[law, shape, radius], steps=steps, size=size, models=models, error=error
    )


def reduce(packets, kind="chromatic", load=channels.load):
    cells = beam.collect(packets, kind, STEPS)

    def summary(rows):
        return dict(
            counts={k: sum(r["counts"][k] for r in rows) for k in rows[0]["counts"]},
            cuts=np.sum([r["cuts"] for r in rows], axis=0).tolist(),
            minimum=min(
                (r["minimum"] for r in rows if r["minimum"] is not None), default=None
            ),
            example=rows[list(beam.e.stars.GRID).index(("stress", "smooth", 120))],
        )

    return dict(
        order=list(t.load()),
        models={
            k: {
                str(d): {
                    b: summary([r[k][str(d)][b] for r in cells])
                    for b in ["historical", *load()]
                }
                for d in tied.DISTANCES
            }
            for k in epochs.KEYS
        },
    )


if __name__ == "__main__":
    beam.dispatch("chromatic", packet, reduce)
