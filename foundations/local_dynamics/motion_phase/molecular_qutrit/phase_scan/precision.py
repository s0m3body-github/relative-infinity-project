"""Plan independent, mirrored blocks using the archived repeat variance as a pilot."""

import argparse
from math import sqrt
from statistics import variance
from pathlib import Path
from scipy.stats import chi2, nct, t
from .. import records
from .acquisition import PHASES, WEIGHTS
from .scans import write

GAPS = (0.02033, 0.09636, 0.19116)


def pilot():
    data = records.calibrated()
    out = {}
    for route, key in (("A", "1122"), ("B", "0011")):
        groups = [data[records.folder(s, route)][key] for s in records.STATES[:-1]]
        df = sum(len(g) - 1 for g in groups)
        var = sum((len(g) - 1) * variance(g) for g in groups) / df
        held = variance(data[records.folder("12", route)][key])
        out[route] = (
            sqrt(var),
            sqrt(float(var) * df / chi2.ppf(0.025, df)),
            sqrt(held),
        )
    return out


def power(n, gap, sd, alpha=0.05):
    # Probability that the two-sided Student interval lies on the true side.
    return nct.sf(t.ppf(1 - alpha / 2, n - 1), n - 1, sqrt(n) * gap / sd)


def required(gap, sd, alpha=0.05):
    lo, hi = 1, 2
    while power(hi, gap, sd, alpha) < 0.9:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if power(mid, gap, sd, alpha) >= 0.9:
            hi = mid
        else:
            lo = mid
    return hi


def size():
    s = pilot()
    out = []
    for degree, weights in WEIGHTS.items():
        l1 = sum(abs(w) for w in weights)
        l2 = sum(w * w for w in weights)
        for k, scenario in enumerate(
            (
                "four other inputs",
                "upper variance sensitivity",
                "target scatter sensitivity",
            )
        ):
            a, b = s["A"][k], s["B"][k]
            for dependence, sd in (
                ("independent integrations", sqrt((a * a + b * b) * l2 / 2)),
                ("arbitrary within block", float(l1) * (a + b)),
            ):
                for gap in GAPS:
                    n = required(gap, sd)
                    out.append(
                        dict(
                            harmonics=degree,
                            noise=scenario,
                            dependence=dependence,
                            gap=gap,
                            sd_A=a,
                            sd_B=b,
                            block_sd=sd,
                            blocks=n,
                            blocks_at_assay_interval=(
                                required(gap, sd, 0.01) if degree == 2 else n
                            ),
                            integrations=20 * n,
                            power=power(n, gap, sd),
                            power_previous=power(n - 1, gap, sd) if n > 2 else "",
                        )
                    )
    return out


def receiver():
    import csv

    path = Path(__file__).parents[1] / "phase_cycle" / "phase_readings.csv"
    with path.open() as f:
        rows = list(csv.DictReader(f))
    out = []
    groups = sorted({(r["correlation"], r["witness"], r["placement"]) for r in rows})
    for corr, witness, placement in groups:
        d = {
            round(float(r["phase_degrees"]), 7): (float(r["A"]), float(r["B"]))
            for r in rows
            if (r["correlation"], r["witness"], r["placement"])
            == (corr, witness, placement)
        }
        a, b = d[0.0]
        deg = 2 if placement == "interior" else 1
        worst = sum(
            abs(float(w)) * (abs(d[p][0]) + abs(d[p][1]))
            for p, w in zip(PHASES, WEIGHTS[deg])
        )
        out.append(
            dict(
                correlation=corr,
                witness=witness,
                placement=placement,
                gap=a - b,
                common_alpha_cancels=True,
                A_gain_at_tie=b / a,
                per_phase_fraction_at_tie=abs(a - b) / worst,
            )
        )
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    arg.out.mkdir(exist_ok=True, parents=True)
    write(arg.out / "power.csv", size())
    write(arg.out / "receiver.csv", receiver())
