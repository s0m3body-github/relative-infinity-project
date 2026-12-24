"""Finite local preference for unlike contacts, conditional on the spherical optical model."""

import sys
from fractions import Fraction as F
from math import comb
from gravity.spherical_collapse.exchange import ordering, shadow
from gravity.compact_binary.strong_fall import records
from gravity.compact_binary.strong_fall.moving_shell import m87
from .science import evidence, verdict


def survey(n):
    hist = list(ordering.layouts(n))
    if sum(count for _, count in hist) != comb(n, n // 2):
        raise ArithmeticError("Incomplete set of balanced arrangements")
    limits = {
        r["prior"]: (F(r["credible68_low"]), F(r["credible68_high"]))
        for r in records.rows(records.SGRA)
    }
    for r in records.rows(records.HERE / "shadow_variants.csv"):
        key = "/".join(
            r[k] for k in ("reconstruction", "prior", "emission_calibration")
        )
        mid = F(r["mean"])
        limits[key] = (mid - F(r["minus68"]), mid + F(r["plus68"]))
    for label, profile in m87.inference().items():
        if label != "stellar":
            qs = profile["fractional_excess_quantiles"]
            limits["M87/" + label] = (F(qs[0]), F(qs[-1]))
    rows = []
    for defects, count in hist:
        e = F(defects, n)
        delta = shadow._curve((e, 1 - 2 * e, e))[-1]
        rows.append((defects, count, delta))
    cases = {}
    for q in (F(1), F(1, 2), F(1, 4), F(1, 8), F(1, 16), F(0)):
        # q is a relative weight PER same-kind bond. There are two per defect.
        weights = [nwords * q ** (2 * k) for k, nwords, _ in rows]
        total = sum(weights)

        def inside(interval, delta):
            lo, hi = interval
            if delta.high < lo or delta.low > hi:
                return False
            if lo <= delta.low <= delta.high <= hi:
                return True
            raise ArithmeticError("Increase precision at an observational endpoint")

        probabilities = {
            label: float(
                sum(w for w, (_, _, d) in zip(weights, rows) if inside(interval, d))
                / total
            )
            for label, interval in limits.items()
        }
        joint = (
            max(limits[k][0] for k in ("VLTI", "Keck", "M87/combined")),
            min(limits[k][1] for k in ("VLTI", "Keck", "M87/combined")),
        )
        cases[str(q)] = dict(
            mean_excess=sum(
                float(w / total) * float(d.low + d.high) / 2
                for w, (_, _, d) in zip(weights, rows)
            ),
            per_reduction=probabilities,
            joint_layout_fraction=float(
                sum(w for w, (_, _, d) in zip(weights, rows) if inside(joint, d))
                / total
            ),
        )
    return dict(
        sites=n,
        cases=cases,
        bounds={k: list(map(float, v)) for k, v in limits.items()},
        classes=[[k, nwords, float(d.low), float(d.high)] for k, nwords, d in rows],
        universal_clock_excess=float(records.shadow_excess(None).low),
        reference_excess=0.0,
    )


if __name__ == "__main__":
    evidence("ordered-shadow", survey(int(sys.argv[1])))
    verdict("diagnostic")
