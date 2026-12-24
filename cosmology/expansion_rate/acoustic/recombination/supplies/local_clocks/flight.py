"""Date the published MICROSCOPE segments and estimate a change in differential fall."""

import argparse
import csv
import re
import subprocess
from collections import defaultdict
from datetime import date
from fractions import Fraction as F
from math import sqrt
from pathlib import Path

from gravity.orbits.geodetic.material import microscope_tables

HERE = Path(__file__).parent
ORBIT_SECONDS = 5946
SEGMENTS = Path(microscope_tables.__file__).parent / "data/microscope_segments.csv"


def extract(pdf, output):
    lines = subprocess.check_output(
        ["pdftotext", "-layout", pdf, "-"], text=True
    ).splitlines()
    sessions = {}
    selected = []
    for line in lines:
        session = re.match(
            r"\s*(\d+)\s+V[23]\s+(201[678]-\d\d-\d\d)\s+(\d+\.\d+)\s+", line
        )
        if session:
            sessions[session[1]] = session[2], session[3]
        segment = re.fullmatch(
            r"\s*(\d+(?:-\d+)?)\s+(\d+)\s+(\d+) to (\d+)\s+(\d+)\s*", line
        )
        if segment:
            name, length, first, last, _ = segment.groups()
            if int(length) != 1 + int(last) - int(first):
                raise ValueError("Inconsistent segment length")
            selected.append((name, *sessions[name.split("-")[0]], first, last))
    with SEGMENTS.open() as stream:
        names = {r["segment"] for r in csv.DictReader(stream)}
    if len(selected) != len(names) or {r[0] for r in selected} != names:
        raise ValueError(
            "The selected orbital intervals must cover every measurement once"
        )
    with output.open("w", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["segment", "calendar_start", "session_orbit", "first", "last"])
        writer.writerows(selected)


def dated_segments():
    epoch = (date(2016, 4, 26) - date(1858, 11, 17)).days + F(3785, 86400)
    with (HERE / "flight-dates.csv").open() as stream:
        rows = list(csv.DictReader(stream))

    def midpoint(row):
        session = F(row["session_orbit"]) - 1
        # The first and last indexed orbits are both included.
        offset = F(int(row["first"]) + int(row["last"]) - 1, 2)
        return epoch + (session + offset) * F(ORBIT_SECONDS, 86400)

    return {r["segment"]: midpoint(r) for r in rows}


def estimates():
    dates = dated_segments()
    with SEGMENTS.open() as stream:
        rows = list(csv.DictReader(stream))
    result = defaultdict(dict)
    for name in ("SUEP", "SUREF"):
        sel = [r for r in rows if r["instrument"] == name]
        t = [dates[r["segment"]] / F("365.25") for r in sel]
        for estimator, axis in [("adam", "x"), ("mecm", "x"), ("adam", "z")]:
            values = [F(r[f"{axis}_{estimator}"]) for r in sel]
            weights = [1 / F(r[f"se_{axis}_{estimator}"]) ** 2 for r in sel]
            midpoint = sum(a * b for a, b in zip(t, weights, strict=True)) / sum(
                weights
            )
            dt = [v - midpoint for v in t]
            info = sum(a * a * w for a, w in zip(dt, weights, strict=True))
            contrasts = [a * w / info for a, w in zip(dt, weights, strict=True)]
            slope = sum(q * y for q, y in zip(contrasts, values, strict=True))
            intercept = sum(w * y for w, y in zip(weights, values, strict=True)) / sum(
                weights
            )
            chisq = sum(
                w * (y - intercept - slope * a) ** 2
                for w, y, a in zip(weights, values, dt, strict=True)
            )
            sys = sum(
                abs(q) * F(r["systematic"]) for q, r in zip(contrasts, sel, strict=True)
            )
            result[name][estimator if axis == "x" else "quadrature"] = {
                "segments": len(sel),
                "slope": float(slope),
                "slope_error": sqrt(1 / info),
                "systematic_slope_upper": float(sys),
                "chi2": float(chisq),
                "dof": len(t) - 2,
                "span_years": float(max(t) - min(t)),
            }
    return dict(result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    extract(a.pdf, a.output)
