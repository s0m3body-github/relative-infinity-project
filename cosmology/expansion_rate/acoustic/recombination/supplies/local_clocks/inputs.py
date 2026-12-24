"""Reduce the solar composition profiles, published PTB table and orbital calendar."""

import argparse
import csv
import itertools
import json
import subprocess
import zipfile
from fractions import Fraction as F
from pathlib import Path

import erfa
import numpy as np
from astropy.time import Time
from numpy.polynomial.legendre import leggauss

from .bipm import fetch

SOLAR = (
    "https://zenodo.org/api/records/10822316/files/SolarModels_ICE2023_v1.2.zip/content"
)
PTB = "https://arxiv.org/pdf/2005.07408"
SCALE = 10**14


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def solar_models(path):
    models = {}
    with zipfile.ZipFile(path) as archive:
        for name in sorted(p for p in archive.namelist() if "/struct+nu_" in p):
            lines = archive.read(name).decode().splitlines()
            header = lines[0].split()[1:]
            indexes = [
                header.index(c) for c in ("R_sun", "mass_sun", "H1", "He3", "He4")
            ]
            nodes = []
            for line in lines[1:]:
                t = line.split()
                r, m, h, he3, he4 = (F(t[i]) for i in indexes)
                heavy = 1 - h - he3 - he4
                half = (1 + h) / 2 + he3 / 6
                nodes.append((r, min(F(1), max(F(0), m)), half - heavy / 10, half))
            total_lo = total_hi = upper_center = 0
            for (r0, m0, lo0, hi0), (r1, m1, lo1, hi1) in itertools.pairwise(nodes):
                dm = m1 - m0
                if dm < 0 or r1 <= r0:
                    raise ValueError("Nonmonotone stellar table.")
                # Piecewise homogeneous shell with the mean endpoint composition.
                dl = dm * (lo0 + lo1) / 2
                du = dm * (hi0 + hi1) / 2
                total_lo += (dl * SCALE).__floor__()
                total_hi += (du * SCALE).__ceil__()
                center = F(3, 2) * (r1 + r0) / (r1 * r1 + r1 * r0 + r0 * r0)
                upper_center += (du * center * SCALE).__ceil__()
            models[name.split("_")[-1][:-4]] = {
                "electrons_lo": str(F(total_lo, SCALE)),
                "electrons_hi": str(F(total_hi, SCALE)),
                "center_upper": str(F(upper_center, SCALE)),
                "shells": len(nodes) - 1,
            }
    return models


def ptb_table(path):
    text = subprocess.check_output(["pdftotext", "-layout", path, "-"]).decode()
    start = text.index("57772         ")
    end = text.index("\nAverage ", start)
    rows = []
    for line in text[start:end].splitlines():
        # The PDF places the two fountains in separate columns, including missing entries.
        head = line[:38].split()
        if not head:
            continue
        for fountain, block in [("CSF1", line[38:84]), ("CSF2", line[84:])]:
            data = block.split()
            if not data:
                continue
            duration, ua, ub, frequency, total = data
            rows.append(
                {
                    "mjd": head[0],
                    "fountain": fountain,
                    "days": duration,
                    "sr_type_b": head[-2],
                    "extrapolation": head[-1],
                    "cs_type_a": ua,
                    "cs_type_b": ub,
                    "published_offset_Hz": frequency,
                    "total_Hz": total,
                }
            )
    return rows


def orbit_average(start, end, order=8):
    nodes, weights = leggauss(order)
    panels = max(1, int(np.ceil((end - start) / 5)))
    mids = start + (np.arange(panels) + 0.5) * (end - start) / panels
    times = (mids[:, None] + (end - start) / (2 * panels) * nodes).ravel()
    t = Time(times, format="mjd", scale="utc").tdb
    h, _ = erfa.epv00(t.jd1, t.jd2)
    return float(
        ((1 / np.linalg.norm(h["p"], axis=1)).reshape(panels, order) @ weights).mean()
        / 2
    )


def generate(work, out):
    solar = solar_models(fetch(SOLAR, work / "solar.zip"))
    (out / "sun.json").write_text(json.dumps(solar, indent=2) + "\n")
    ptb = ptb_table(fetch(PTB, work / "papers/sr-ptb.pdf"))
    write_csv(out / "ptb-strontium.csv", ptb)
    with (out / "bipm-windows.csv").open() as stream:
        dates = {(int(r["start"]), int(r["end"])) for r in csv.DictReader(stream)}
    dates.update((int(r["mjd"]),) * 2 for r in ptb)
    results = []
    for a, b in sorted(dates):
        res = orbit_average(a, b)
        assert abs(res - orbit_average(a, b, 16)) < 2e-10
        results.append({"start": a, "end": b, "mean_inverse_au": f"{res:.14f}"})
    write_csv(out / "orbit.csv", results)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("work", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    (a.work / "papers").mkdir(parents=True, exist_ok=True)
    generate(a.work, a.output)
