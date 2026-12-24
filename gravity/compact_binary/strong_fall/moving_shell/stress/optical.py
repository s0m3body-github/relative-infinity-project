"""Reproduce the J0348 velocity fit and the independent stellar-grid sensitivity."""

import argparse
import csv
import hashlib
import re
import subprocess
from math import cos, log10, pi, sin, sqrt
from pathlib import Path
from urllib.parse import urlencode
from urllib.request import urlopen

from simulator.comparison import rows

HERE = Path(__file__).parent
DAYS = 0.102424061371
KP = 30.008235
GRID = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/557/A19&logTe=3.96..4.05&logg=5.7..6.3&-out.max=10000"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
GAIA_QUERY = (
    "SELECT source_id,parallax,parallax_error,phot_g_mean_mag,pmra,pmdec "
    "FROM gaiadr3.gaia_source WHERE source_id=3273288485744249344"
)
PAPER_HASH = "ff6401665f0b9c38d80240144c4c86350be95eb2b41d41913fce939996ac5b83"


def recover(out):
    out.mkdir(parents=True, exist_ok=True)
    for name, url in (
        ("optical.pdf", "https://arxiv.org/pdf/1304.6875v1"),
        ("althaus.tsv", GRID),
        (
            "gaia.csv",
            GAIA_TAP
            + "?"
            + urlencode(
                {
                    "REQUEST": "doQuery",
                    "LANG": "ADQL",
                    "FORMAT": "csv",
                    "QUERY": GAIA_QUERY,
                }
            ),
        ),
    ):
        path = out / name
        if not path.exists():
            with urlopen(url, timeout=45) as source:
                path.write_bytes(source.read())
    if hashlib.sha256((out / "optical.pdf").read_bytes()).hexdigest() != PAPER_HASH:
        raise ValueError("Check the edition of the VLT observing table")
    table = subprocess.check_output(
        ["pdftotext", "-layout", str(out / "optical.pdf"), "-"], text=True
    )
    pattern = (
        r"(?:^|\s)(\d+)\s+(5591[56]\.\d+)\s+(0\.\d+)\s+100\s+"
        r"([\d.]+)\s+([-\d.]+)\s+[+-]?[\d.]+\s+([+-]?[\d.]+) ± ([\d.]+)\s+"
        r"([+-]?[\d.]+) ± ([\d.]+)\s*$"
    )
    records = [
        m.groups()
        for line in table.replace("−", "-").splitlines()
        if (m := re.search(pattern, line))
    ]
    if [int(r[0]) for r in records] != list(range(1, 35)):
        raise ValueError("Expected 34 pairs of velocities in exposure order")
    grid = []
    for line in (out / "althaus.tsv").read_text().splitlines():
        if re.match(r"\s*[34]\.\d+\t", line):
            grid.append([c.strip() for c in line.split("\t")[:4]])
    if len(grid) != 70 or any(not all(row) for row in grid):
        raise ValueError("Expected the complete 10 by 7 catalogue rectangle")
    for name, hdr, data in (
        (
            "velocities.csv",
            (
                "id",
                "mjd",
                "phase",
                "exposure_s",
                "rotation_deg",
                "comparison",
                "comparison_sd",
                "wd",
                "wd_sd",
            ),
            records,
        ),
        ("stellar-grid.csv", ("logTe", "logg", "mass", "fit_sd"), grid),
    ):
        with (out / name).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(hdr)
            writer.writerows(data)


def velocities(sample="selected", smear=True, phases=None, exclude_ids=()):
    points = []
    for r in rows(HERE / "velocities.csv"):
        n = int(r["id"])
        if n in exclude_ids or (sample != "all" and (n <= 8 or n == 15)):
            continue
        if (sample == "night1" and n >= 17) or (sample == "night2" and n < 17):
            continue
        angle = pi * float(r["exposure_s"]) / (DAYS * 86400)
        phase = float(r["phase"]) if phases is None else phases[n]
        x = -cos(2 * pi * phase) * (sin(angle) / angle if smear else 1)
        y = float(r["wd"]) - float(r["comparison"])
        w = 1 / (float(r["wd_sd"]) ** 2 + float(r["comparison_sd"]) ** 2)
        points.append((x, y, w))
    total = sum(w for _, _, w in points)
    x0 = sum(x * w for x, _, w in points) / total
    y0 = sum(y * w for _, y, w in points) / total
    var = sum(w * (x - x0) ** 2 for x, _, w in points)
    amplitude = sum(w * (x - x0) * (y - y0) for x, y, w in points) / var
    zero = y0 - amplitude * x0
    chi = sum(w * (y - zero - amplitude * x) ** 2 for x, y, w in points)
    return {
        "n": len(points),
        "semi_amplitude_km_s": amplitude,
        "sd_km_s": 1 / sqrt(var),
        "zero_km_s": zero,
        "chi_square": chi,
        "dof": len(points) - 2,
        "ratio": amplitude / KP,
        "ratio_sd": 1 / (KP * sqrt(var)),
    }


def interpolate(grid, x, y):
    xs, ys = (sorted({key[i] for key in grid}) for i in (0, 1))

    def weights(nodes, value):
        if not nodes[0] <= value <= nodes[-1]:
            raise ValueError("Calibration outside the tabulated range")
        if value in nodes:
            return [(value, 1)]
        hi = next(idx for idx, v in enumerate(nodes) if v > value)
        a, b = nodes[hi - 1 : hi + 1]
        return [(a, (b - value) / (b - a)), (b, (value - a) / (b - a))]

    return sum(
        wx * wy * grid[a, b] for a, wx in weights(xs, x) for b, wy in weights(ys, y)
    )


def extremes(grid, x_range, y_range):
    # A bilinear cell takes its extrema at the corners, including clipped boundary cells.
    x0, x1 = x_range
    y0, y1 = y_range
    xs = {x0, x1} | {x for x, _ in grid if x0 < x < x1}
    ys = {y0, y1} | {y for _, y in grid if y0 < y < y1}
    values = [interpolate(grid, x, y) for x in xs for y in ys]
    return min(values), max(values)


def mass_grid():
    records = rows(HERE / "stellar-grid.csv")
    grid = {(float(r["logTe"]), float(r["logg"])): float(r["mass"]) for r in records}
    err = {(float(r["logTe"]), float(r["logg"])): float(r["fit_sd"]) for r in records}
    return grid, err


def stellar_mass(three_d=False):
    """Keep the original atmospheric errors. Vary stat and systematic terms in the same direction."""
    temp, g = 10120, 6.035
    tr = [temp - 2 * (47 + 90), temp + 2 * (47 + 90)]
    gr = [g - 2 * (0.032 + 0.060), g + 2 * (0.032 + 0.060)]
    if three_d:
        # Tremblay Tables 3 and 4 for a 1D ML2/alpha=0.8 input spectrum.
        ts = (9500, 10000, 10500)
        gs = (5.5, 6.0, 6.5)
        shifts = (
            ((-243, -557, -151), (-155, -237, -466), (78, -116, -211)),
            ((0.006, 0.056, -0.150), (0.044, 0.021, 0.004), (0.037, 0.027, 0.002)),
        )
        cal = [
            {(t, h): row[j] for t, row in zip(ts, table) for j, h in enumerate(gs)}
            for table in shifts
        ]
        dt, dg = [extremes(c, tr, gr) for c in cal]
        temp, g = temp + interpolate(cal[0], temp, g), g + interpolate(cal[1], temp, g)
        tr = [a + b for a, b in zip(tr, dt)]
        gr = [a + b for a, b in zip(gr, dg)]
    mass, err = mass_grid()
    log_t = [log10(v) for v in tr]
    lower = extremes({k: v - 2 * err[k] for k, v in mass.items()}, log_t, gr)[0]
    upper = extremes({k: v + 2 * err[k] for k, v in mass.items()}, log_t, gr)[1]
    return {
        "temperature": temp,
        "log_g": g,
        "mass": interpolate(mass, log10(temp), g),
        "local_fit_sd": interpolate(err, log10(temp), g),
        "outer_mass_box": [lower, upper],
        "temperature_box": tr,
        "log_g_box": gr,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recover", type=Path, required=True)
    recover(parser.parse_args().recover)
