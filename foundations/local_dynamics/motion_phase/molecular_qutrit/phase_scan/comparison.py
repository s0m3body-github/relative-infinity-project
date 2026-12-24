"""Score whole scans and the central held-out arc separately, retaining every failure."""

from math import sqrt
from statistics import mean


def errors(points, key):
    return sqrt(mean((r[key] - r["observed"]) ** 2 for r in points))


def score_sets(rows, group, in_arc, candidate, baseline):
    result = []
    for name in sorted({r[group] for r in rows}):
        pts = [r for r in rows if r[group] == name]
        for scope, tests in [
            ("all", pts),
            ("central arc", [r for r in pts if in_arc(r)]),
        ]:
            h = errors(tests, candidate)
            b = errors(tests, baseline)
            result.append(
                dict(
                    run=name,
                    scope=scope,
                    n=len(tests),
                    rms=h,
                    baseline_rms=b,
                    passes=h < b,
                )
            )
    return result
