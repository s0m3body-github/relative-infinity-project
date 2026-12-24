"""Track the 140 degree ratio using the same signed interference split as at 20 degrees."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
from pathlib import Path
import numpy as np
from . import coherence_forward as f


def counts(waves):
    s, p0, p1 = abs(waves.sum(axis=0)) ** 2 @ f.WEIGHT
    return np.array([s, p0 + 2 * p1])


def terms(old, new):
    a, b, c = [
        f.interference(x, y, f.WEIGHT)
        for x, y in zip(old.transpose(1, 0, 2), new.transpose(1, 0, 2), strict=True)
    ]
    return np.column_stack((a, b + 2 * c))


def separate(d, jumps, release):
    angle = d.det.angles.index(140)
    amp = np.zeros((33, 3, 2), complex)
    amp[0] = d.base[angle, 1:]
    for j, k, h, col in d.modes:
        if h == 0:
            continue
        if release[j][:, k].any():
            raise ValueError("Unexpected release into a bound channel")
        ix = slice(h - 1, h - 1 + col.shape[1])
        bare = col[angle, :, None] * d.packets[j]["start"][:, k]
        amp[j, ix] += bare
        amp[0, ix] -= bare
        amp[16 + j, ix] += col[angle, :, None] * jumps[j][0, :, k]
    amp *= np.sqrt(d.speed[angle, 1:, None])
    z = counts(amp)
    np.testing.assert_allclose(z, d.counts(jumps, release)[68], rtol=0.0, atol=2e-10)
    return z, amp


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("folder", "extra", "source", "full", "forecast", "out"):
        parser.add_argument(k, type=Path)
    f.study(
        **vars(parser.parse_args()),
        row=68,
        extract=separate,
        split=terms,
        code=__file__
    )
