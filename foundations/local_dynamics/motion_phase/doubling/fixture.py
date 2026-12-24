"""Standard-library paired predictions on the two closest raw camera timing pairs."""

from collections import defaultdict
from fractions import Fraction as Q
from math import asin, sin, sqrt
from statistics import mean

from .analysis import HERE, table


def camera_records():
    groups = defaultdict(list)
    for r in table(HERE / "kim.csv"):
        assert int(r["repeat"]) == len(groups[Q(r["time_us"])])
        groups[Q(r["time_us"])].append(
            (int(r["loaded_bits"]), int(r["recaptured_bits"]))
        )
    return groups


def site_counts(frames, omitted):
    for site in range(23):
        mask = 1 << site
        detected = [
            bool(after & mask)
            for i, (before, after) in enumerate(frames)
            if i != omitted and before & mask
        ]
        yield len(detected) - sum(detected), len(detected)


def pulse_pairs(groups):
    maxt = max(groups)
    early = [t for t in groups if t <= maxt / 2]
    for target in sorted(t for t in groups if t > maxt / 2):
        t = min(early, key=lambda v: abs(target - 2 * v))
        if abs(target - 2 * t) <= Q(".005"):
            yield t, target


def moments(frames, reference, omitted):
    first, second = [], []
    for k, n in site_counts(frames, omitted):
        p = Q(k, n)
        first.append(p)
        if reference:
            # Infer the raw loss rotation, then remove the finite-shot bias.
            rot = n / (n - 1) * sin(2 * asin(sqrt(float(p)))) ** 2
            second.append(float(p) - rot / 4)
        else:
            second.append(Q(k * (k - 1), n * (n - 1)))
    return mean(first), mean(second)


def loss(frames, omitted):
    return mean(Q(k, n) for k, n in site_counts(frames, omitted))


def calibration(groups, reference, omitted):
    early = {t: v for t, v in groups.items() if t <= max(groups) / 2}
    (pair,) = pulse_pairs(early)
    t, target = pair
    a = loss(early[0], omitted)
    m, m2 = moments(early[t], reference, omitted)
    gain = 4 * (m2 - 2 * a * m + a * a) / (4 * m - 3 * a - loss(early[target], omitted))
    return a, gain


def measurements(groups, reference=False, omitted=None, transfer=False):
    a, gain = calibration(groups, reference, omitted) if transfer else (0, 1)
    for t, target in pulse_pairs(groups):
        m, m2 = moments(groups[t], reference, omitted)
        pred = 4 * m - 3 * a - 4 * (m2 - 2 * a * m + a * a) / gain
        yield t, target, pred, loss(groups[target], omitted)


def close_pairs(reference=False, transfer=False):
    groups = camera_records()
    rows = list(measurements(groups, reference, transfer=transfer))
    signed = mean(p - o for t, T, p, o in rows)
    jk = [
        mean(p - o for t, T, p, o in measurements(groups, reference, i, transfer))
        for i in range(26)
    ]
    se = sqrt(25 / 26 * sum((x - mean(jk)) ** 2 for x in jk))
    a, gain = calibration(groups, reference, None) if transfer else (0, 1)
    allowance = mean(Q(22, 7) * 2 * abs(T - 2 * t) * gain for t, T, p, o in rows)
    return rows, {
        "mean_residual": float(signed),
        "sweep_jackknife_se": se,
        "offset": float(a),
        "upper_readout": float(a + gain),
        "mean_timing_allowance": float(allowance),
        "consistent_within_allowance": bool(abs(signed) <= 1.96 * se + allowance),
    }
