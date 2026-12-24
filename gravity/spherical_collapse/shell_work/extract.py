"""Reduce public 1-AU radiometry and hourly solar-wind observations to reusable daily records."""

import argparse
import csv
from collections import defaultdict
from datetime import date, timedelta
from hashlib import sha256
from math import cos, radians, sin
from pathlib import Path

DATA = Path(__file__).with_name("data")
SORCE = (
    "https://lasp.colorado.edu/data/sorce/tsi_data/daily/sorce_tsi_L3_c24h_latest.txt"
)
ULYSSES = "https://spdf.gsfc.nasa.gov/pub/data/ulysses/merged/"
OMNI = "https://spdf.gsfc.nasa.gov/pub/data/omni/low_res_omni/"


def write(path, header, rows):
    with path.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)


def irradiance(path, out):
    rows = []
    for line in path.read_text().splitlines():
        if not line or line.startswith(";"):
            continue
        a = line.split()
        if a[-1] == "0" and float(a[4]) > 0:
            ymd = a[0][:8]
            rows.append((f"{ymd[:4]}-{ymd[4:6]}-{ymd[6:]}", a[4], a[5], a[6]))
    write(
        out / "irradiance.csv",
        ["utc", "tsi_W_m2", "absolute_1sigma_W_m2", "precision_1sigma_W_m2"],
        rows,
    )


def wind(files, ulysses, out):
    daily = defaultdict(lambda: [0, 0.0, 0.0, 0.0, 0.0])
    days = {}
    for f in files:
        for line in f.read_text().splitlines():
            a = line.split()
            year, doy = map(int, a[:2])
            key = (year, doy)
            if key not in days:
                days[key] = date(year, 1, 1) + timedelta(days=doy - 1)
            if ulysses:
                r, lat = map(float, a[3:5])
                speed, theta, phi, p, alpha = map(float, a[11:16])
                sector = (
                    min(9, int(5 * (1 + sin(radians(lat))))) if abs(lat) <= 90 else -1
                )
                if r >= 999 or sector < 0 or max(p, alpha) >= 99.99999:
                    continue
            else:
                r, lat, sector = 1.0, 0.0, 0
                p, speed, phi, theta, ratio = map(float, a[23:28])
                alpha = p * ratio
                if p >= 999.9 or ratio >= 9.999:
                    continue
            if (
                speed >= 9999
                or abs(phi) > 180
                or abs(theta) > 90
                or min(speed, p, alpha) < 0
            ):
                continue
            vr = speed * cos(radians(theta)) * cos(radians(phi))
            # r² density times RTN radial speed, in number per cm² per second at 1 AU.
            k = r * r * vr * 1e5
            g = daily[(days[key], sector)]
            g[0] += 1
            g[1] += p * k
            g[2] += alpha * k
            g[3] += lat
            g[4] += (r - 1) * 149597870.7 / (vr * 86400) if vr > 0 else 0
    rows = []
    for (day, sector), (n, p, a, lat, lag) in sorted(daily.items()):
        rows.append(
            (day, sector, n, f"{p/n:.4f}", f"{a/n:.4f}", f"{lat/n:.4f}", f"{lag/n:.4f}")
        )
    write(
        out / ("ulysses.csv" if ulysses else "omni.csv"),
        [
            "utc",
            "solid_angle_bin",
            "n",
            "proton_flux",
            "alpha_flux",
            "latitude_deg",
            "lag_days",
        ],
        rows,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    files = (
        [args.raw / "sorce_daily.txt"]
        + [args.raw / "ulysses" / f"uly_{y}.asc" for y in range(1990, 2010)]
        + [args.raw / "omni" / f"omni2_{y}.dat" for y in range(1991, 2018)]
    )
    irradiance(files[0], args.out)
    wind(files[1:21], True, args.out)
    wind(files[21:], False, args.out)
    write(
        args.out / "solar_archives.csv",
        ["file", "sha256", "url"],
        [
            (
                str(f.relative_to(args.raw)),
                sha256(f.read_bytes()).hexdigest(),
                (
                    SORCE
                    if f == files[0]
                    else (ULYSSES if f in files[1:21] else OMNI) + f.name
                ),
            )
            for f in files
        ],
    )


if __name__ == "__main__":
    main()
