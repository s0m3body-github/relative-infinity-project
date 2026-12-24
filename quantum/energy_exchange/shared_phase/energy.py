"""Roushan supplementary energy branches. Read the measured curves in the authors' two copies."""

import argparse
import csv
from hashlib import sha256
from itertools import permutations
from math import pi, cos, sin
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
import numpy as np
from PIL import Image
from simulator.local import rotation
from fractions import Fraction as Q

HERE = Path(__file__).resolve().parent
ARCHIVE = "4e9833dc600b49ecb5c594095e7a60209a27867d108ad974c52a1149295721ba"
GROUP = "6e1f058107753d36aa66e097aa76f0dcc3f5929b00e23a1c73f6e04c80cba835"


def write(path, rows):
    with path.open("w") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def page_image(pdf, page, digest):
    if sha256(pdf.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unexpected source PDF: {pdf}")
    with TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "figure"
        subprocess.run(
            ["pdfimages", "-png", "-f", str(page), "-l", str(page), pdf, prefix],
            check=True,
        )
        with Image.open(str(prefix) + "-000.png") as image:
            return np.asarray(image.convert("RGB")).astype(int)


def color_read(image, x, lo, hi, color):
    pixels = image[lo:hi, x]
    ys = np.flatnonzero(np.max(abs(pixels - color), axis=1) <= 14) + lo
    if not len(ys):
        return None
    if np.ptp(ys) > 15:
        raise ValueError(f"Ambiguous curve at column {x}: {ys}")
    return np.median(ys), ys[0], ys[-1]


def extract(pdf, group, out):
    out.mkdir(parents=True, exist_ok=True)
    a = page_image(pdf, 12, ARCHIVE)
    g = page_image(group, 13, GROUP)
    # Exclude columns with protruding black frame/ticks. Recover the black *curve*
    # inside the tick-free vertical range; the display spans roughly +/-2.15.
    data = []
    for x in range(98, 498):
        for name, color in (
            ("olive", (128, 109, 17)),
            ("orange", (198, 93, 3)),
            ("black", (0, 0, 0)),
        ):
            band = color_read(a, x, 523, 728, color)
            if band is None:
                continue
            y, top, bottom = band
            data.append(
                dict(
                    branch=name,
                    pixel=x,
                    flux_turns=(x - 297.5) / 206,
                    measured=(625.75 - y) / 50.875,
                    stroke_low=(625.75 - bottom - 1) / 50.875,
                    stroke_high=(625.75 - top + 1) / 50.875,
                )
            )
    write(out / "energy_curves.csv", data)
    other = []
    for j in range(32):
        u = Q(2 * j - 31, 32)
        x = round(322 + 239 * u)
        for rank, color in enumerate(((0, 0, 212), (7, 96, 26), (122, 4, 3))):
            band = color_read(g, x, 233, 442, color)
            if band is not None:
                other.append(
                    dict(
                        flux_turns=float(u),
                        rank=rank,
                        pixel=x,
                        measured=(337.75 - band[0]) / 49.5,
                    )
                )
    write(out / "energy_replot.csv", other)
    current = []
    for j in range(32):
        u = Q(2 * j - 31, 32)
        x = round(933.5 + 245 * u)
        column = g[252:439, x]
        ys = np.flatnonzero(np.max(abs(column - 164), axis=1) <= 10) + 252
        for run in np.split(ys, np.flatnonzero(np.diff(ys) > 1) + 1):
            if len(run) >= 3:
                current.append(
                    dict(
                        flux_turns=float(u),
                        pixel=x,
                        first_y=int(run[0]),
                        last_y=int(run[-1]),
                        direct=(345.25 - np.mean(run)) / 131,
                    )
                )
    write(out / "visible_current.csv", current)


def check_current(rows, out):
    # The gray tomography traces carry no branch colors. Exhaust all assignments
    # within each column. Occluded curves supply no observations.
    result = []
    for u in sorted({float(r["flux_turns"]) for r in rows}):
        z = [r for r in rows if float(r["flux_turns"]) == u]
        currents = [-2 * sin(2 * pi * (u + m) / 3) / 3 for m in (0, 1, -1)]
        observed = [float(r["direct"]) for r in z]
        assignments = list(permutations(currents, len(z)))
        if not assignments:
            raise ValueError("More visible gray traces than physical branches")
        distance = lambda a: sum((o - v) ** 2 for o, v in zip(observed, a))
        best = min(assignments, key=distance)
        worst = max(assignments, key=distance)
        for r, o, v, vmax in zip(z, observed, best, worst):
            result.append(
                dict(
                    **r,
                    best_assignment=v,
                    best_minus_observed=v - o,
                    worst_assignment=vmax,
                    worst_minus_observed=vmax - o,
                    zero_minus_observed=-o,
                )
            )
    write(out / "current_assignments.csv", result)


def analyse(curves, replot, out):
    data = {(r["branch"], int(r["pixel"])): r for r in curves}
    rows = []
    for j in range(32):
        u = Q(2 * j - 31, 32)
        x = round(Q(595, 2) + 206 * u)
        group = []
        for name, m in (("black", 0), ("olive", 1), ("orange", -1)):
            r = data.get((name, x))
            if r is None:
                continue
            obs = float(r["measured"])
            # Sorted branches in the second print of the data have a separate axis calibration.
            keep = float(2 * rotation((u + m) / 3)[0])
            ref = 2 * cos(2 * pi * (float(u) + m) / 3)
            rad = 2 * cos((float(u) + 2 * pi * m) / 3)
            group.append(
                dict(
                    branch=name,
                    flux_turns=float(u),
                    pixel=x,
                    observed=obs,
                    stroke_low=float(r["stroke_low"]),
                    stroke_high=float(r["stroke_high"]),
                    retained=keep,
                    standard=ref,
                    erased=0,
                    raw_radians=rad,
                    half_scale=ref / 2,
                    retained_minus_observed=keep - obs,
                    standard_minus_observed=ref - obs,
                    retained_minus_standard=keep - ref,
                    erased_minus_observed=-obs,
                )
            )
        if len(group) == 3:
            obs_mean = np.mean([r["observed"] for r in group])
            sorted_group = sorted(group, key=lambda r: r["observed"])
            for rank, r in enumerate(sorted_group):
                val = replot.get((float(u), rank))
                r.update(
                    common_oracle_minus_observed=obs_mean - r["observed"],
                    replot_minus_observed="" if val is None else val - r["observed"],
                )
        else:
            for r in group:
                r.update(common_oracle_minus_observed="", replot_minus_observed="")
        rows.extend(group)
    write(out / "energy_predictions.csv", rows)
    summary = []
    for branch in ("black", "olive", "orange", "all"):
        z = [r for r in rows if branch == "all" or r["branch"] == branch]

        def rms(values):
            return float(np.sqrt(np.mean(np.square(values))))

        summary.append(
            dict(
                branch=branch,
                points=len(z),
                **{
                    k + "_rms": rms([r[k] - r["observed"] for r in z])
                    for k in (
                        "retained",
                        "standard",
                        "erased",
                        "raw_radians",
                        "half_scale",
                    )
                },
                common_floor=rms(
                    [
                        r["common_oracle_minus_observed"]
                        for r in z
                        if r["common_oracle_minus_observed"] != ""
                    ]
                ),
                replot_rms=rms(
                    [
                        r["replot_minus_observed"]
                        for r in z
                        if r["replot_minus_observed"] != ""
                    ]
                ),
            )
        )
    write(out / "energy_scores.csv", summary)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--group", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/shared-phase"))
    a = p.parse_args()
    a.out.mkdir(exist_ok=True, parents=True)
    if bool(a.archive) != bool(a.group):
        p.error("Supply both primary PDFs to extract")
    source = HERE / "data"
    if a.archive:
        extract(a.archive, a.group, a.out)
        source = a.out
    with (source / "energy_curves.csv").open() as f, (
        source / "energy_replot.csv"
    ).open() as g:
        analyse(
            list(csv.DictReader(f)),
            {
                (float(r["flux_turns"]), int(r["rank"])): float(r["measured"])
                for r in csv.DictReader(g)
            },
            a.out,
        )
    with (source / "visible_current.csv").open() as f:
        check_current(list(csv.DictReader(f)), a.out)
