"""Invert a finite ring preparation criterion for each paired image reduction."""

from fractions import Fraction as F
import sys
from pathlib import Path
from .ordered_shadow import survey
from .data import save


def upper_weight(classes, last, target):
    """Bracket the largest equal-bond weight with at least the requested coverage."""
    if last < 0:
        return None

    def inside(q):
        a, b = q.numerator**2, q.denominator**2
        m = len(classes) - 1
        weights = [row[1] * a**k * b ** (m - k) for k, row in enumerate(classes)]
        return sum(weights[: last + 1]) >= target * sum(weights)

    lo, hi = F(0), F(1)
    if inside(hi):
        return [1.0, 1.0]
    for _ in range(24):
        mid = (lo + hi) / 2
        if inside(mid):
            lo = mid
        else:
            hi = mid
    return list(map(float, (lo, hi)))


def sensitivity(n):
    r = survey(n)
    out = {}
    classes = r["classes"]
    for label, interval in r["bounds"].items():
        if "VLTI" not in label:
            continue
        limits = [
            interval,
            r["bounds"][label.replace("VLTI", "Keck")],
            r["bounds"]["M87/combined"],
        ]
        lo, hi = max(x[0] for x in limits), min(x[1] for x in limits)
        allowed = []
        for i, _, a, b in classes:
            if lo <= a <= b <= hi:
                allowed.append(i)
            elif not (b < lo or a > hi):
                raise ArithmeticError("Unresolved endpoint")
        if allowed != list(range(len(allowed))):
            raise ArithmeticError("Expected an initial segment")
        last = len(allowed) - 1
        out[label] = dict(
            bounds=[lo, hi],
            reference=lo <= 0 <= hi,
            last=last,
            q50=upper_weight(classes, last, F(1, 2)),
            q95=upper_weight(classes, last, F(19, 20)),
        )
    return out


if __name__ == "__main__":
    result = {n: sensitivity(n) for n in (64, 128, 256, 512)}
    for n, r in result.items():
        print(n, r["VLTI"])
    for k, v in result[256].items():
        print(k, v["last"], v["q95"])
    save(Path(sys.argv[1]), result)
