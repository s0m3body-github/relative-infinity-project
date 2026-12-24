"""Generate a molecular acquisition sheet or score complete signed blocks."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from math import sqrt
from pathlib import Path
from statistics import mean, stdev
from .. import records
from .acquisition import PHASES, combine, raw_sign, schedule
from .scans import write

FIELDS = ("block", "slot", "route", "phase_deg", "echo", "thermal01", "thermal12")


def scale():
    raw = records.echoes()
    basis = records.folder("0", "initial")
    alpha_times_ref01 = mean(raw[basis]["0011"]) / mean(
        records.calibrated()[basis]["0011"]
    )
    return alpha_times_ref01 * mean(raw["Thermal_state"]["1122"])


def block(rows, divisor):
    expected = schedule()
    if (
        len(rows) != len(expected)
        or len({r["block"] for r in rows}) != 1
        or divisor <= 0
    ):
        raise ValueError(
            "Require one complete block and a positive fixed display scale"
        )
    vals = defaultdict(list)
    refs = set()
    for i, r in enumerate(sorted(rows, key=lambda x: int(x["slot"]))):
        pair = r["route"], int(r["phase_deg"])
        if pair != expected[i] or int(r["slot"]) != i + 1:
            raise ValueError("Setting does not match the mirror schedule")
        vals[pair].append(F(str(r["echo"])))
        refs.add((F(str(r["thermal01"])), F(str(r["thermal12"]))))
    if len(refs) != 1:
        raise ValueError(
            "Repeat the same independently estimated thermal means on all block rows"
        )
    ref01, ref12 = refs.pop()
    signal = {r: {d: mean(vals[r, d]) for d in PHASES} for r in ("A", "B")}
    out = {}
    for deg, key in [(1, "primary_gap"), (2, "second_order_gap")]:
        a, b = [combine(signal[r], deg) for r in ("A", "B")]
        out[key] = float(raw_sign(a, b, ref01, ref12) / divisor)
    for r, conversion in [("A", F("1.083") * ref01), ("B", ref12)]:
        v = signal[r]
        h = (v[60] + v[-60]) / 2
        even = (2 * h + v[180]) / 3 - (v[90] + v[-90]) / 2
        odd = float(v[60] - v[-60]) - sqrt(3) / 2 * float(v[90] - v[-90])
        out[r + "_even_check"] = float(even * conversion / divisor)
        out[r + "_odd_check"] = odd * float(conversion / divisor)
    return out


def evaluate(file):
    from scipy.stats import t

    with file.open(newline="") as f:
        groups = defaultdict(list)
        for r in csv.DictReader(f):
            groups[r["block"]].append(r)
    if len(groups) < 2:
        raise ValueError(
            "Two or more independent completed blocks are needed for a repeat interval"
        )
    dv = scale()
    data = [block(rows, dv) for rows in groups.values()]
    n = len(data)
    scores = []
    for key in data[0]:
        x = [r[key] for r in data]
        # Single primary and a separate Bonferroni family of five secondary contrasts.
        alpha = 0.05 if key == "primary_gap" else 0.05 / 5
        width = t.ppf(1 - alpha / 2, n - 1) * stdev(x) / sqrt(n)
        centre = mean(x)
        scores.append(
            dict(
                contrast=key,
                blocks=n,
                mean=centre,
                half_width=width,
                lower=centre - width,
                upper=centre + width,
                alpha=alpha,
            )
        )
    return scores


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--blank-blocks", type=int)
    cmd.add_argument("--read", type=Path)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    if arg.read:
        write(arg.out, evaluate(arg.read))
    else:
        if arg.blank_blocks < 1:
            p.error("Positive block count required")
        with arg.out.open("x", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(FIELDS)
            for b in range(1, arg.blank_blocks + 1):
                for i, (r, d) in enumerate(schedule(), 1):
                    writer.writerow([b, i, r, d, "", "", ""])
