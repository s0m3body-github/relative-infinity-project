"""Score matched first-harmonic forecasts and optionally open the archived zero-phase target."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from math import sqrt
from pathlib import Path
from statistics import mean, stdev
from scipy.stats import t

from .. import records
from ..phase_scan import acquisition, assay
from ..phase_scan.scans import write
from .sheet import METHODS


def interval(values, alpha):
    return (
        float(t.ppf(1 - alpha / 2, len(values) - 1)) * stdev(values) / sqrt(len(values))
    )


def forecasts(directory):
    with (directory / "slots.csv").open(newline="") as stream:
        slots = list(csv.DictReader(stream))
    reference = records.echoes()["Thermal_state"]
    alpha = assay.scale() / (mean(reference["0011"]) * mean(reference["1122"]))
    weights = dict(zip(acquisition.PHASES, acquisition.WEIGHTS[1], strict=True))
    output = {}
    for method in METHODS:
        rows = [r for r in slots if r["method"] == method]
        if not rows or any(not r["x"] for r in rows):
            continue
        by_block = defaultdict(lambda: defaultdict(list))
        for r in rows:
            factor = (F("1.083") if r["route"] == "A" else 1) / alpha
            weight = weights[int(r["phase_deg"])] * factor / 2
            by_block[int(r["block"])][r["route"]].append(
                (weight * F(r["x"]), abs(weight) * F(r["radius"]))
            )
        values = {k: [] for k in ("A", "B", "gap")}
        for block in sorted(by_block):
            a, b = [
                tuple(map(sum, zip(*by_block[block][route], strict=True)))
                for route in ("A", "B")
            ]
            for k, item in (("A", a), ("B", b), ("gap", (a[0] - b[0], a[1] + b[1]))):
                values[k].append(tuple(map(float, item)))
        output[method] = values, {
            (r["block"], r["slot"]) for r in rows if r["status"] != "within bounds"
        }
    return output


def compare(directory, unseal):
    result = []
    data = forecasts(directory)
    archived = {}
    if unseal:
        original = records.calibrated()
        for route, key in (("A", "1122"), ("B", "0011")):
            archived[route] = list(
                map(float, original[records.folder("12", route)][key])
            )

    def add(method, what, values, exceeded, measured_sets=(), family=1):
        centres, radii = zip(*values, strict=True)
        if len(centres) < 2:
            raise ValueError("At least two independent blocks are required")
        # Bonferroni covers all means entering this individual contrast.
        level = 0.05 / ((1 + len(measured_sets)) * family)
        observed = sum(sign * mean(v) for sign, v in measured_sets)
        centre = mean(centres) - observed
        sampling = interval(centres, level) + sum(
            interval(v, level) for _, v in measured_sets
        )
        bound = mean(radii)
        # Centring cannot increase the Euclidean norm of a vector of errors.
        # This also encloses the Student width of the unknown ideal block values.
        n = len(centres)
        width_allowance = t.ppf(1 - level / 2, n - 1) * sqrt(
            sum(radius**2 for radius in radii) / (n * (n - 1))
        )
        result.append(
            dict(
                method=method,
                comparison=what,
                blocks=len(values),
                forecast=mean(centres),
                observed=observed if measured_sets else "",
                estimate=centre,
                sampling_half_width=sampling,
                instrument_bound=bound,
                sampling_width_allowance=width_allowance,
                lower=centre - sampling - bound - width_allowance,
                upper=centre + sampling + bound + width_allowance,
                slots_exceeding_checks=len(exceeded),
            )
        )

    for method, (values, failed) in data.items():
        add(method, "forecast_gap", values["gap"], failed)
        if unseal:
            add(method, "A_minus_archived_A", values["A"], failed, [(1, archived["A"])])
            add(
                method,
                "gap_minus_archived_gap",
                values["gap"],
                failed,
                [(1, archived["A"]), (-1, archived["B"])],
            )
    for m, n in combinations(data, 2):
        v, f = data[m]
        w, g = data[n]
        diff = [
            (x - y, a + b) for (x, a), (y, b) in zip(v["gap"], w["gap"], strict=True)
        ]
        add(f"{m} minus {n}", "paired_forecast_difference", diff, f | g, family=3)
    if not result:
        raise ValueError("No complete method resolves a forecast")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument(
        "--read", type=Path, required=True, help="directory produced by sheet"
    )
    p.add_argument(
        "--unseal",
        action="store_true",
        help="compare frozen forecasts to original zero-phase means",
    )
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    if arg.out.exists():
        p.error("Use a new output file for each analysis")
    write(arg.out, compare(arg.read, arg.unseal))
