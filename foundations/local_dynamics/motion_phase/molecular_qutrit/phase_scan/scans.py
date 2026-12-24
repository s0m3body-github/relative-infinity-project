"""Held-out molecular number and pair-parity measurements on the published grids."""

import argparse
import csv
from collections import defaultdict
from dataclasses import dataclass
from hashlib import sha256
from io import StringIO
from math import acos, cos, sin, sqrt, pi, prod
from pathlib import Path
from statistics import mean, variance
from zipfile import ZipFile
from ..phase_cycle.calcium import weights, wrap

DATA = Path(__file__).with_name("data")


def interpolate(phases, values, target, frequency):
    coeff = weights([frequency * t for t in phases], frequency * target)
    return sum(w * y for w, y in zip(coeff, values, strict=True))


def cardinal(phases, t):
    """Cardinal weights for a real trigonometric polynomial of degree (n−1)/2."""
    return [
        prod(
            sin((t - v) / 2) / sin((u - v) / 2) for j, v in enumerate(phases) if i != j
        )
        for i, u in enumerate(phases)
    ]


def linear(coeff, values):
    return sum(w * y for w, y in zip(coeff, values, strict=True))


def count_scans():
    archive = DATA / "gregory.zip"
    if (
        sha256(archive.read_bytes()).hexdigest()
        != "7e691ce0956b61b22e338ec65be82e9e45b9ce00eb1ffa64936e04a88f200e04"
    ):
        raise ValueError("Unexpected Gregory dataset")
    with ZipFile(archive) as z:
        for path in sorted(z.namelist()):
            if "/Raw data/" not in path or not path.endswith(".csv"):
                continue
            rows = iter(csv.reader(StringIO(z.read(path).decode("utf-8-sig"))))
            for row in rows:
                if row[:2] == ["File", "Phase (pi rad)"]:
                    break
            else:
                raise ValueError("Missing phase header")
            data = defaultdict(list)
            for file, p, value in rows:
                if file:
                    data[float(p)].append(float(value))
            if set(data) != set(i / 4 for i in range(-4, 5)):
                raise ValueError("Changed phase grid")
            yield Path(path).stem, data


def score_counts(scan, moments, endpoint, endpoint_var):
    ph = [-pi / 2, pi / 2, pi]
    y = [moments[-0.5][0], moments[0.5][0], endpoint]
    calibration_var = [moments[-0.5][1], moments[0.5][1], endpoint_var]
    out = []
    for x, (observed, var, n) in sorted(moments.items()):
        if abs(x) in (0.5, 1.0):
            continue
        w = weights(ph, pi * x)
        pred = linear(w, y)
        centre = (y[0] + y[1]) / 2
        reference = (
            centre + (centre - y[2]) * cos(pi * x) + (y[1] - y[0]) / 2 * sin(pi * x)
        )
        control_var = sum(a * a * v for a, v in zip(w, calibration_var))
        out.append(
            dict(
                scan=scan,
                phase_pi=x,
                n=n,
                observed=observed,
                observed_se=sqrt(var),
                prediction=pred,
                standard=reference,
                prediction_minus_observed=pred - observed,
                standard_minus_observed=reference - observed,
                prediction_minus_standard=pred - reference,
                residual_se=sqrt(control_var + var),
                constant=mean(y),
            )
        )
    return out


def counts():
    out = []
    for scan, data in count_scans():
        # Both endpoints describe the same physical drive, acquired separately.
        endpoint = data[-1.0] + data[1.0]
        moments = {x: (mean(v), variance(v) / len(v), len(v)) for x, v in data.items()}
        out.extend(
            score_counts(
                scan, moments, mean(endpoint), variance(endpoint) / len(endpoint)
            )
        )
    return out


def detuning_counts():
    with ZipFile(DATA / "gregory.zip") as archive:
        text = archive.read("DOI/Fig 2/(c).csv").decode("utf-8-sig")
    sets = {}
    for label, y, error in csv.reader(StringIO(text)):
        if label.startswith("("):
            block = {}
            sets[label.strip()] = block
        elif label and not label.startswith("Phase"):
            block[float(label)] = (float(y), float(error) ** 2, "")
    out = []
    for name, m in sets.items():
        out.extend(
            score_counts(name, m, (m[-1][0] + m[1][0]) / 2, (m[-1][1] + m[1][1]) / 4)
        )
    return out


@dataclass(frozen=True)
class Parity:
    t: float
    y: float
    lower: float
    upper: float
    simulation: float


def parity_readings(panel):
    with (DATA / f"ruttley_3{panel}.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = list(csv.DictReader(f))
    theory = [
        (float(r["SIM Readout pulse phase phi (rad)"]), float(r["SIM Parity"]))
        for r in rows
        if r["SIM Parity"]
    ]
    theory.sort()
    measured = []
    for r in rows:
        if not r["Parity"]:
            continue
        t = float(r["Readout pulse phase phi (rad)"])
        left, right = next(
            (a, b) for a, b in zip(theory, theory[1:]) if a[0] <= t <= b[0]
        )
        sim = left[1] + (right[1] - left[1]) * (t - left[0]) / (right[0] - left[0])
        measured.append(
            Parity(
                t,
                float(r["Parity"]),
                float(r["Parity lower error"]),
                float(r["Parity upper error"]),
                sim,
            )
        )
    return measured


def parity(panel):
    rows = parity_readings(panel)
    allowed = [i for i, r in enumerate(rows) if abs(wrap(r.t)) >= pi / 3]
    requested = (-pi / 3, pi / 3, pi, -acos(-0.25), acos(-0.25))
    indices = [
        min(allowed, key=lambda i: (abs(wrap(rows[i].t - t)), i)) for t in requested
    ]
    if len(set(indices)) != 5:
        raise ValueError("Overlapping calibration settings")
    ctrl = [rows[i] for i in indices]
    ph = [r.t for r in ctrl]
    y = [r.y for r in ctrl]
    out = []
    for i, r in enumerate(rows):
        c = weights([2 * t for t in ph[:3]], 2 * r.t)
        h = linear(c, y[:3])
        first = interpolate(ph[:3], y[:3], r.t, 1)
        full = linear(cardinal(ph, r.t), y)
        # Directional envelopes retain asymmetric uncertainty; no joint coverage assigned.
        lower = sum(
            abs(w) * (v.lower if w >= 0 else v.upper) for w, v in zip(c, ctrl[:3])
        )
        upper = sum(
            abs(w) * (v.upper if w >= 0 else v.lower) for w, v in zip(c, ctrl[:3])
        )
        role = (
            "control3" if i in indices[:3] else ("extra2" if i in indices else "held")
        )
        out.append(
            dict(
                panel=panel,
                phase_rad=r.t,
                role=role,
                central=abs(wrap(r.t)) < pi / 3,
                observed=r.y,
                lower=r.lower,
                upper=r.upper,
                first=first,
                prediction=h,
                full=full,
                standard=r.simulation,
                prediction_minus_observed=h - r.y,
                standard_minus_observed=r.simulation - r.y,
                prediction_minus_standard=h - r.simulation,
                forecast_lower=h - lower,
                forecast_upper=h + upper,
            )
        )
    return out


def write(path, rows):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    arg.out.mkdir(exist_ok=True, parents=True)
    write(arg.out / "count_forecasts.csv", counts())
    write(arg.out / "detuning_forecasts.csv", detuning_counts())
    write(arg.out / "parity_forecasts.csv", parity("e") + parity("f"))
