"""Outer enclosures and actual witnesses for the two previously incompatible settings."""

import argparse
import json
from math import hypot, sqrt
from pathlib import Path
import numpy as np
from ..angular_exchange import heldout, primary
from ..channel_transfer import transfer
from ... import readout
from . import calibration, model


def scalar(data, run, e, angle, kind):
    short = dict(run, partials={str(e): run["partials"][str(e)]})
    modes = model.modes(data, short, kind)
    f = readout.amplitudes(short, e, angle)
    d, r = [readout.amplitudes(a, e, angle, topup=False) for a in modes]
    beta = model.local_strength(short, kind, 1, e)
    curve = transfer.curve(short, e, angle, "excitation", modes)
    rates = [
        sqrt(f[a][0] * w * (2 if a == 3 else 1))
        * (abs(d[a][1][s]) + abs(r[a][1][s]))
        * abs(beta)
        for a in (1, 2, 3)
        for s, w in enumerate(readout.SPIN_WEIGHTS)
    ]
    return (lambda g: curve.value(g * beta)), hypot(*rates)


def runs(mask, edges):
    intervals = []
    for i, yes in enumerate(mask):
        if not yes:
            continue
        if intervals and intervals[-1][1] == edges[i]:
            intervals[-1][1] = float(edges[i + 1])
        else:
            intervals.append([float(edges[i]), float(edges[i + 1])])
    return intervals


def check(count, kind, n=8192):
    run = model.collision(count)
    data = model.material(count)
    fifty = next(r for r in heldout.observations() if r["angle_deg"] == 67)
    high = next(r for r in primary.points("summed") if r.angle == 100)
    settings = [
        (50.0, 67, fifty["wide_low"], fifty["wide_high"]),
        (54.4, 100, high.observed - high.two_sd, high.observed + high.two_sd),
    ]
    edges = np.linspace(-1, 1, n + 1)
    centres = (edges[1:] + edges[:-1]) / 2
    accepts = []
    possible = []
    result = []
    for e, a, lo, hi in settings:
        if kind in model.SCALARS:
            predict, L = scalar(data, run, e, a, kind)
        else:
            beta = model.local_strength(run, kind, 1, e)
            evaluate, slope = calibration.coulomb_curves(
                data,
                run,
                [{"angle_deg": a}],
                energy=e,
                calibrate=False,
                maximum=abs(beta),
            )
            L = float(abs(beta) * slope[0])
            predict = lambda g: float(evaluate(g * beta)[0])
        values = np.sqrt(np.maximum(0.0, [predict(g) for g in centres]))
        # ||f||_w has the same Lipschitz bound as f in the weighted norm.
        pad = L / n + 1e-10
        inner = (values >= sqrt(lo)) & (values <= sqrt(hi))
        outer = (values + pad >= sqrt(lo)) & (values - pad <= sqrt(hi))
        result.append(
            dict(
                energy=e,
                angle=a,
                window=[lo, hi],
                amplitude_lipschitz=L,
                outer_strengths=runs(outer, edges),
                accepted_midpoints=int(sum(inner)),
            )
        )
        possible.append(outer)
        accepts.append(inner)
    both = possible[0] & possible[1]
    witnesses = centres[accepts[0] & accepts[1]]
    return dict(
        count=count,
        kind=kind,
        cells=n,
        settings=result,
        common_outer_strengths=runs(both, edges),
        common_midpoints=len(witnesses),
        example=float(witnesses[len(witnesses) // 2]) if len(witnesses) else None,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.write_text(
        json.dumps(
            {
                k: check(args.count, k)
                for k in ("uniform", "coulomb", "orbital-coulomb", "full")
            },
            indent=2,
        )
        + "\n"
    )
