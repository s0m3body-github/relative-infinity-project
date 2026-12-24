"""Bound the effect of any spin-independent site record at the turn of an ideal walk."""
import unittest

import numpy as np

from rip_queue.science import evidence, verdict
from . import tagloss as t

# Six balanced rotations each way and one normalized initial spin.
NORM = 2**13


def measured(site):
    row, = [r for r in t.w.POSITIONS if r["panel"] == "4B" and int(r["site"]) == site]
    return float(row["observed"]), float(row["se"])


def power(v):
    return np.sum(v*v, axis=(-2, -1))


def paths():
    """Axes at output are final site, site at reversal, spin, real or imaginary."""
    coin = np.array([[1, 1], [-1, 1]], dtype=np.int64)
    state = np.zeros((27, 7, 2, 2), dtype=np.int64)
    state[13, 0] = np.eye(2, dtype=np.int64)

    def shift(v, d):
        y = np.zeros_like(v)
        for spin in (0, 1):
            y[:, :, spin] = np.roll(v[:, :, spin], d*(1-2*spin), axis=0)
        if y[[0, -1]].any():
            raise ValueError("outside light cone")
        return y

    steps = [1, -1]*3
    for d in steps:
        state = shift(coin @ state, d)
    split = np.zeros_like(state)
    for k in range(7):
        pos = 7+2*k
        split[pos, k] = state[pos, 0]
    for d in reversed(steps):
        split = coin.T @ shift(split, -d)
    return split[1::2]


def outer_limit(active):
    if len(active) != 2 or (active[0]+active[1]).any():
        raise ValueError("expected cancelling pair")
    return int(4*power(active[0]))/NORM


def main():
    from . import test_turn_record
    tests = unittest.defaultTestLoader.loadTestsFromModule(test_turn_record)
    if not unittest.TextTestRunner().run(tests).wasSuccessful():
        raise AssertionError("turn record controls")
    v = paths()
    coherent = power(v.sum(axis=1))/NORM
    recorded = power(v).sum(axis=1)/NORM
    mean, width = measured(0)
    # Sensitivity only. Invert the centre to describe a mixture of the two limits.
    q = (1-mean)/(1-recorded[6])
    rows = []
    for i, (a, b) in enumerate(zip(coherent, recorded)):
        obs, bar = measured(i-6)
        fitted = a + q*(b-a)
        result = dict(site=i-6, observed=obs, se=bar, ideal=a, recorded=b, conditional=fitted,
                      ideal_minus_observed=a-obs, conditional_minus_observed=fitted-obs,
                      conditional_in_two=bool(abs(fitted-obs) <= 2*bar),
                      ideal_in_two=bool(abs(a-obs) <= 2*bar))
        if abs(i-6) == 5:
            active = v[i][power(v[i]) > 0]
            result.update(contributions=active.tolist(), limit=outer_limit(active),
                          lower=obs-2*bar, upper=obs+2*bar)
        rows.append(result)
    evidence("turn", dict(denominator=NORM, centre_conditioned_fraction=q,
                          admissible=bool(0 <= q <= 1), rows=rows, integer_paths=v.tolist()))
    verdict("diagnostic")


if __name__ == "__main__":
    main()
