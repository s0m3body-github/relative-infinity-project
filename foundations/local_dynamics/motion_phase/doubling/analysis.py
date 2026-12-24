"""Predict independent doubled-duration measurements from published site probabilities."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as Q
from math import acos, cos, sqrt
from pathlib import Path
from statistics import mean, NormalDist

HERE = Path(__file__).resolve().parent


def table(path):
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def doubled(p):
    return 4 * p * (1 - p)


def resolved(values):
    return mean(doubled(p) for p in values)


def standard(values):
    # Conventional Bloch rotation: cos(theta) = 1-2p; double the angle.
    return mean(
        (1 - cos(2 * acos(max(-1, min(1, 1 - 2 * float(p)))))) / 2 for p in values
    )


def records(source):
    groups = defaultdict(lambda: defaultdict(dict))
    for r in table(HERE / (source + ".csv")):
        groups[r["setting"]][Q(r["time_us"])][r["site"]] = tuple(
            Q(r[k]) for k in ("excited", "error_low", "error_high")
        )
    return groups


def band(first, target, lo, hi, width):
    minima, maxima = [], []
    for p, minus, plus in first.values():
        a = max(0, (p - width * minus - lo) / (hi - lo))
        b = min(1, (p + width * plus - lo) / (hi - lo))
        if a > b:
            return "outside readout"
        minima.append(min(doubled(a), doubled(b)))
        maxima.append(doubled(min(b, max(a, Q(1, 2)))))
    obs_lo = mean(max(0, p - width * minus) for p, minus, plus in target.values())
    obs_hi = mean(min(1, p + width * plus) for p, minus, plus in target.values())
    if obs_hi < lo + (hi - lo) * mean(minima):
        return "below"
    if obs_lo > lo + (hi - lo) * mean(maxima):
        return "above"
    return "overlap"


def point_scores(source, endpoints=None):
    """First and second halves are disjoint. The same sites get equal weight throughout."""
    rows = []
    for setting, g in records(source).items():
        tmax = max(g)
        for t, first in sorted(g.items()):
            if not (tmax / 4 < t <= tmax / 2 and 2 * t in g):
                continue
            assert set(first) == set(g[2 * t])
            val = [v[0] for v in first.values()]
            obs = mean(v[0] for v in g[2 * t].values())
            lo, hi = endpoints or (Q(0), Q(1))
            p = [(v - lo) / (hi - lo) for v in val]
            pred = lo + (hi - lo) * resolved(p)
            pooled = lo + (hi - lo) * doubled(mean(p))
            # For a sensitivity with out-of-range estimates, retain the polynomial
            # extrapolation and flag the missing physical inverse in the reference.
            ref = (
                lo + float(hi - lo) * standard(p)
                if all(0 <= x <= 1 for x in p)
                else None
            )
            rows.append(
                dict(
                    source=source,
                    setting=setting,
                    time_us=float(t),
                    double_us=float(2 * t),
                    sites=len(p),
                    observed=float(obs),
                    resolved=float(pred),
                    pooled=float(pooled),
                    standard=ref,
                    resolved_minus_obs=float(pred - obs),
                    pooled_minus_obs=float(pooled - obs),
                    standard_minus_obs=None if ref is None else ref - float(obs),
                    finite_minus_standard=None if ref is None else float(pred) - ref,
                    between_variance=float(mean((x - mean(p)) ** 2 for x in p)),
                    display_1=band(first, g[2 * t], lo, hi, 1),
                    display_2=band(first, g[2 * t], lo, hi, 2),
                    outside_readout=sum(not 0 <= x <= 1 for x in p),
                )
            )
    return rows


def summary(rows):
    for setting in dict.fromkeys(r["setting"] for r in rows):
        a = [r for r in rows if r["setting"] == setting]
        print(
            setting,
            len(a),
            *[
                round(sqrt(mean(r[k] ** 2 for r in a)), 5)
                for k in ("resolved_minus_obs", "pooled_minus_obs")
            ],
            round(mean(r["resolved_minus_obs"] for r in a), 5),
            round(max(r["between_variance"] for r in a), 5)
        )


def li_zero_control():
    """Each site's zero-pulse loss fixes its intercept. Unit excited-loss efficiency."""
    out = []
    for setting, g in records("li").items():
        offsets = {k: r[0] for k, r in g[0].items()}
        for t, first in sorted(g.items()):
            if not (max(g) / 4 < t <= max(g) / 2 and 2 * t in g):
                continue
            val = {k: (r[0] - offsets[k]) / (1 - offsets[k]) for k, r in first.items()}
            pred = mean(
                offsets[k] + (1 - offsets[k]) * doubled(x) for k, x in val.items()
            )
            pooled = mean(offsets.values()) + (1 - mean(offsets.values())) * doubled(
                mean(val.values())
            )
            obs = mean(r[0] for r in g[2 * t].values())
            out.append(
                dict(
                    setting=setting,
                    time_us=float(t),
                    double_us=float(2 * t),
                    measured=float(obs),
                    resolved_minus_obs=float(pred - obs),
                    pooled_minus_obs=float(pooled - obs),
                    between_variance=float(
                        mean((x - mean(val.values())) ** 2 for x in val.values())
                    ),
                    outside_readout=sum(not 0 <= x <= 1 for x in val.values()),
                )
            )
    return out


def array_transfer(source):
    """Learn a common effective gain on early pairs and score later pairs."""
    rows = []
    for setting, g in records(source).items():
        end = max(g)
        offset = mean(v[0] for v in g[0].values())

        def terms(t):
            p = [v[0] - offset for v in g[t].values()]
            return 4 * mean(p) + offset, 4 * mean(x * x for x in p), 4 * mean(p) ** 2

        train = [t for t in g if 0 < t <= end / 4 and 2 * t in g]
        held = [t for t in g if end / 4 < t <= end / 2 and 2 * t in g]
        mean_y = lambda t: mean(v[0] for v in g[t].values())
        coeff = [terms(t) for t in train]

        def gain(k):
            return sum(c[k] ** 2 for c in coeff) / sum(
                c[k] * (c[0] - mean_y(2 * t)) for c, t in zip(coeff, train)
            )

        site_gain, pooled_gain = gain(1), gain(2)
        for t in sorted(held):
            c, k, h = terms(t)
            obs = mean_y(2 * t)
            rows.append(
                dict(
                    setting=setting,
                    time_us=float(t),
                    double_us=float(2 * t),
                    training_pairs=len(train),
                    offset=float(offset),
                    site_top=float(offset + site_gain),
                    pool_top=float(offset + pooled_gain),
                    measured=float(obs),
                    resolved=float(c - k / site_gain),
                    pooled=float(c - h / pooled_gain),
                )
            )
    return rows


def switched_drive(data=None, window="late"):
    """Transfer both readout endpoints from the other run; no calibration on targets."""
    g = records("li") if data is None else data
    rows = []
    for src, dst in (("drive5", "drive6"), ("drive6", "drive5")):
        train, test = g[src], g[dst]

        def obs(run, t):
            return mean(v[0] for v in run[t].values())

        offset = obs(train, 0)
        pairs = [t for t in train if 0 < t <= max(train) / 4 and 2 * t in train]
        # Exactly one of two sites is illuminated; its single rate is inferred
        # from the mean at t. A common effective gain absorbs imperfect contrast.
        dk = [
            (
                4 * (obs(train, t) - offset) ** 2,
                4 * obs(train, t) - 3 * offset - obs(train, 2 * t),
            )
            for t in pairs
        ]
        gain = sum(k * k for k, d in dk) / sum(k * d for k, d in dk)
        gains = {"other_run": gain, "half_addressed": Q(1, 2), "uniform": Q(1)}
        for t in sorted(test):
            cutoff = max(test) / 4 if window == "late" else 0
            if not (cutoff < t <= max(test) / 2 and 2 * t in test):
                continue
            x = obs(test, t) - offset
            r = dict(
                source=src,
                setting=dst,
                time_us=float(t),
                double_us=float(2 * t),
                source_offset=float(offset),
                active_site_gain=float(2 * gain),
                observed=float(obs(test, 2 * t)),
                first_mean=float(obs(test, t)),
            )
            for key, scale in gains.items():
                r[key] = float(offset + 4 * x * (1 - x / scale))
            rows.append(r)
    return rows


def microwave():
    data = defaultdict(dict)
    for r in table(HERE.parent / "polarization/traces.csv"):
        data[r["q"]][int(r["pulse_us"])] = (
            float(r["population"]),
            float(r["figure_se"]),
        )
    rows = []
    # Two observations per comparison; disjoint first & second halves, two lines.
    n = sum(sum(250 < t <= 500 and 2 * t in g for t in g) for g in data.values())
    simultaneous = NormalDist().inv_cdf(1 - 0.05 / (4 * n))
    for line, g in data.items():
        for label, A, C in (
            ("unit", 1, 0),
            ("loss", 0.83, 0),
            ("whole-trace", *((0.810, 0.049) if line == "0" else (0.830, 0.020))),
        ):
            for t, (s, e) in sorted(g.items()):
                if not (250 < t <= 500 and 2 * t in g):
                    continue
                target, te = g[2 * t]
                p = (A - s) / (A - C)
                p2 = (A - target) / (A - C)
                row = dict(
                    line=line,
                    readout=label,
                    time_us=t,
                    first=p,
                    second=p2,
                    upper=doubled(p),
                    second_minus_upper=p2 - doubled(p),
                )
                for name, k in (
                    ("center", 0),
                    ("pointwise", 1.96),
                    ("family", simultaneous),
                ):
                    a = max(0, p - k * e / (A - C))
                    b = min(1, p + k * e / (A - C))
                    c = max(0, p2 - k * te / (A - C))
                    d = min(1, p2 + k * te / (A - C))
                    if a > b or c > d:
                        status = "outside readout"
                    else:
                        upper = doubled(min(b, max(a, 0.5)))
                        status = "exceeds upper" if c > upper else "compatible"
                    row[name] = status
                rows.append(row)
    return rows


def report(out):
    out.mkdir(parents=True, exist_ok=True)
    for source in ("li", "schreiber"):
        points = point_scores(source)
        write(out / (source + "_forecasts.csv"), points)
        summary(points)
    for source in ("li", "schreiber"):
        rows = array_transfer(source)
        write(out / (source + "_transfer.csv"), rows)
        for k in dict.fromkeys(r["setting"] for r in rows):
            rs = [r for r in rows if r["setting"] == k]
            print(
                "Early transfer",
                k,
                rs[0]["training_pairs"],
                round(rs[0]["site_top"], 4),
                round(rs[0]["pool_top"], 4),
                *[
                    round(
                        sqrt(
                            mean(
                                ((r[key] if key else 0.5) - r["measured"]) ** 2
                                for r in rs
                            )
                        ),
                        4,
                    )
                    for key in ("resolved", "pooled", None)
                ]
            )
    write(out / "li_switched_all.csv", switched_drive(window="all"))
    switch = switched_drive()
    write(out / "li_switched.csv", switch)
    for setup in ("drive5", "drive6"):
        rs = [r for r in switch if r["setting"] == setup]
        print(
            "Transferred",
            setup,
            "active gain",
            rs[0]["active_site_gain"],
            [
                round(sqrt(mean((r[k] - r["observed"]) ** 2 for r in rs)), 4)
                for k in ("other_run", "half_addressed", "uniform")
            ],
            "mean signed",
            round(mean(r["other_run"] - r["observed"] for r in rs), 4),
        )
    li = li_zero_control()
    write(out / "li_zero_control.csv", li)
    print("Li zero-pulse sensitivity")
    summary(li)
    sens = point_scores("schreiber", (Q(".08"), Q(".98")))
    write(out / "schreiber_calibrated.csv", sens)
    print("Schreiber readout sensitivity")
    summary(sens)
    m = microwave()
    write(out / "microwave_bounds.csv", m)
    for label in ("unit", "loss", "whole-trace"):
        for q in ("0", "-1"):
            ms = [r for r in m if r["readout"] == label and r["line"] == q]
            print(
                label,
                q,
                len(ms),
                [
                    (
                        sum(r[k] == "exceeds upper" for r in ms),
                        sum(r[k] == "outside readout" for r in ms),
                    )
                    for k in ("center", "pointwise", "family")
                ],
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/pulse-doubling"))
    report(p.parse_args().out)
