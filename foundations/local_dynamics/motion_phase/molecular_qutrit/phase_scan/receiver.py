"""Cancel a common complex receiver gain and baseline using a thermal signal and blank."""

import argparse
import csv
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from statistics import mean
from gravity.static_fields.compare_static_gravity import root_bounds
from .. import records
from . import acquisition, assay
from .scans import write

CHANNELS = ("science", "thermal", "blank")
FIELDS = (
    "block",
    "slot",
    "route",
    "phase_deg",
    *(k + "_" + v for k in CHANNELS for v in ("i", "q", "radius")),
)


def modulus(z):
    return root_bounds(sum(v * v for v in z), 10**12)


def relative(science, thermal, blank, radii=(0, 0, 0)):
    """Real calibrated ratio and outward absolute error from three complex error disks."""
    if min(radii) < 0:
        raise ValueError("Uncertainty radii must be nonnegative")
    (x, y), (a, b) = [
        tuple(F(u) - F(v) for u, v in zip(z, blank, strict=True))
        for z in (science, thermal)
    ]
    es, et, ed = map(F, radii)
    lower = modulus((a, b))[0] - et - ed
    if lower <= 0:
        raise ValueError(
            "Thermal signal relative to blank does not resolve a denominator"
        )
    scale = a * a + b * b
    z = ((x * a + y * b) / scale, (y * a - x * b) / scale)
    e = (es + modulus(z)[1] * et + modulus((z[0] - 1, z[1]))[1] * ed) / lower
    return z[0], e


def convert(file, out):
    with file.open(newline="") as f:
        ratios = []
        for r in csv.DictReader(f):
            sig = [(F(r[k + "_i"]), F(r[k + "_q"])) for k in CHANNELS]
            z, e = relative(*sig, tuple(F(r[k + "_radius"]) for k in CHANNELS))
            ratios.append((r, z, e))
    export_ratios(ratios, out)


def export_ratios(ratios, out):
    """Apply the common archive normalization and propagate per-slot radii."""
    orig = records.echoes()["Thermal_state"]
    t01, t12 = [mean(orig[k]) for k in ("0011", "1122")]
    alpha = assay.scale() / (t01 * t12)
    out.mkdir(exist_ok=True, parents=True)
    converted = []
    groups = defaultdict(list)
    errors = defaultdict(list)
    for r, z, e in ratios:
        route = r["route"]
        if route not in ("A", "B"):
            raise ValueError("Unknown route")
        row = {k: r[k] for k in FIELDS[:4]}
        # Express normalized ratios as raw-equivalent echoes at fixed archived gains.
        row.update(
            echo=str(z * (t12 if route == "A" else t01)),
            thermal01=str(t01),
            thermal12=str(t12),
        )
        groups[r["block"]].append(row)
        errors[r["block"], route, int(r["phase_deg"])].append(
            e * (F("1.083") if route == "A" else 1) / alpha
        )
        converted.append(row)
    if not groups:
        raise ValueError("No measurements")
    bounds = []
    for block, rows in groups.items():
        assay.block(rows, assay.scale())
        for degree, w in acquisition.WEIGHTS.items():
            eps = sum(
                abs(k) * mean(errors[block, route, p])
                for route in ("A", "B")
                for p, k in zip(acquisition.PHASES, w)
            )
            bounds.append(
                dict(block=block, degree=degree, instrument_half_width=str(eps))
            )
    write(out / "signed_echoes.csv", converted)
    write(out / "instrument_bounds.csv", bounds)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    cmd = p.add_mutually_exclusive_group(required=True)
    cmd.add_argument("--read", type=Path)
    cmd.add_argument("--blank-blocks", type=int)
    p.add_argument("--out", type=Path, required=True)
    arg = p.parse_args()
    if arg.read:
        convert(arg.read, arg.out)
    else:
        if arg.blank_blocks < 1:
            p.error("Positive block count required")
        with arg.out.open("x", newline="") as f:
            writer = csv.writer(f)
            writer.writerow(FIELDS)
            for block in range(1, arg.blank_blocks + 1):
                for i, (r, d) in enumerate(acquisition.schedule(), 1):
                    writer.writerow([block, i, r, d] + [""] * 9)
