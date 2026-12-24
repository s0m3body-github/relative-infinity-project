"""Simultaneous 40° and 80° constraints on any shared rotating acceptance."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import sys
import numpy as np
from flint import arb, ctx
from . import radial_aperture as a
from .data import save, sha
from .g_return import jsonable

r, ROOT = a.r, a.ROOT
LIMIT = 3.1


def extrema(p, c, h, error, angle, bins):
    """Outward enclosure on contiguous closed angular bins."""
    rad = arb.pi() / 180
    d = arb("3.1") / bins
    z = [(((angle + d * (2 * i - bins)) * rad).cos() - c) / h for i in range(bins + 1)]
    delta = arb(0, error.upper())
    pairs = np.empty((2, bins))
    for j in range(bins):
        interval = z[j].union(z[j + 1])
        q = p(interval) + delta
        pairs[:, j] = [a.outward(q, -1), a.outward(q, 1)]
    return pairs


def joint(lo, extra=0):
    """Every pair of shifts d2 <= d1 + extra bins is included."""
    m = np.minimum.accumulate(lo[1])
    idx = np.minimum(np.arange(len(m)) + extra, len(m) - 1)
    return float(np.nextafter(np.min(lo[0] + m[idx]), -np.inf))


def study(k, n, bins=8192):
    r.verify("linked")
    doc, data = r.load(k, n)
    t = doc["tests"][r.NAME]
    with ctx.workprec(384):
        rad = arb.pi() / 180
        poses = {}
        checks = []
        logs = {}
        limits = []
        for angle, row in [(40, 61), (80, 100)]:
            c = (angle * rad).cos()
            h = max(
                abs(c - ((angle + d) * rad).cos()) for d in [arb("3.1"), -arb("3.1")]
            )
            (s, p), (es, ep) = a.intensities(data, c, h)
            if angle == 40:
                y = s - p * arb(".464")
                err = es + ep * arb(".464")
                value = y(0)
                checks.extend(
                    abs(float(q(0)) - v) for q, v in zip((s, p), t["counts"][row])
                )
            else:
                q = arb(float(t["counts"][row][1]))
                if abs(q - arb(float(t["orders"][0]))) > arb("1e-8"):
                    raise ValueError("Wrong integral")
                y = (p - q * arb(".00183")) * 8
                err = ep * 8
                checks.append(abs(float(p(0)) - t["counts"][row][0]))
            z = extrema(y, c, h, err, angle, bins)
            limits.append(z)

            def evalat(d):
                x = (((angle + d) * rad).cos() - c) / h
                return float((s(x) / p(x)) if angle == 40 else (p(x) / q))

            poses[angle] = [evalat(arb(str(v))) for v in [-0.5, -0.25, 0, 0.25, 0.5]]
            sign = 1 if angle == 40 else -1
            lo, hi = -3.1, 3.1
            edge = 0.464 if angle == 40 else 0.00183
            if sign * (evalat(lo) - edge) < 0 and sign * (evalat(hi) - edge) > 0:
                for _ in range(49):
                    mid = (lo + hi) / 2
                    if sign * (evalat(mid) - edge) < 0:
                        lo = mid
                    else:
                        hi = mid
                logs[angle] = (lo + hi) / 2
        support = np.array(limits)
        if max(checks) > 1.0e-10:
            raise ArithmeticError(checks)
        lower = joint(support[:, 0])
        left, right = 0, bins
        while right - left > 1:
            mid = (left + right) // 2
            if joint(support[:, 0], mid) > 0:
                left = mid
            else:
                right = mid
        drop = float(np.nextafter(6.2 * left / bins, -np.inf)) if left else 0
        # A point-like independent readout at the indicated offsets is a direct control.
        gap = logs.get(80, 0) - logs.get(40, 0) if len(logs) == 2 else None
        return dict(
            code=sha(__file__),
            algebra=sha(a.__file__),
            source=doc["amplitudes"],
            protocol=sha(ROOT / "linked.sha256"),
            bins=bins,
            support=LIMIT,
            point_error=max(checks),
            lower=lower,
            drop=drop,
            lower_at_drop=joint(support[:, 0], left),
            extra_bins=left,
            shifts=[-0.5, -0.25, 0, 0.25, 0.5],
            readings=poses,
            roots=logs,
            zero_gap=gap,
            low=[a.outward(value, -1), a.outward(y(0), -1)],
            Q=float(q),
        )


if __name__ == "__main__":
    for key in sys.argv[1:]:
        report = study(key[0], int(key[1:]))
        print(
            key,
            report["lower"],
            report["drop"],
            report["roots"],
            report["zero_gap"],
            flush=True,
        )
        save(ROOT / ("linked-" + key + ".json"), jsonable(report))
