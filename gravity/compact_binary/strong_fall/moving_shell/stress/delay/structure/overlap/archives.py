"""Reduce published Figure 22, Figure 4 and selected public MESA profiles."""

import argparse
import csv
import hashlib
from pathlib import Path
import subprocess
from xml.etree import ElementTree

from ..evolution import PDF_SHA256, points

BURKART_SHA = "7aec07dd53334a72501fd1d6f2d1d859b7e6f801326080b0d7e53d94236669ac"
PROFILE_NAMES = (577, 581, 582)


def page(pdf, page_number, digest, svg):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != digest:
        raise ValueError(f"Unrecognized PDF {pdf}")
    subprocess.run(
        [
            "pdftocairo",
            "-f",
            str(page_number),
            "-l",
            str(page_number),
            "-svg",
            str(pdf),
            str(svg),
        ],
        check=True,
    )
    return list(ElementTree.parse(svg).iter("{http://www.w3.org/2000/svg}path"))


def write_csv(path, header, rows):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def radial_curves(paths, out):
    series = []
    for index, name, size in (
        (547, "N2", 2421),
        (548, "L1sq", 2489),
        (7638, "h1", 557),
    ):
        path = paths[index]
        data = points(path.get("d", ""))
        if len(data) != size or path.get("stroke") != "rgb(0%, 0%, 0%)":
            raise ValueError(f"Figure 22 path for {name} has changed")
        for a, b in data:
            x = (a - 3400.664062) / (5612.695312 - 3400.664062)
            y = (
                (b - 7332.1875) / (7802.539062 - 7332.1875)
                if name == "h1"
                else 10 ** (-6 + 6 * (b - 5711.484375) / (7218.398438 - 5711.484375))
            )
            series.append((name, f"{x:.11g}", f"{y:.11g}"))
    write_csv(out / "corsico-1762.csv", ("series", "r_over_R", "value"), series)


def overlaps(paths, out):
    target = next(
        p
        for p in paths
        if p.get("transform") == "matrix(0.1, 0, 0, -0.1, 63.993, 417.079)"
        and p.get("stroke") == "rgb(0%, 0.784302%, 38.401794%)"
    )
    data = list(reversed(points(target.get("d", ""))))
    if len(data) != 500 or any(x[0] <= y[0] for x, y in zip(data, data[1:])):
        raise ValueError("Expected 500 ordered gravity modes in the He10 panel")
    modes = []
    for n, (x, y) in enumerate(data, 1):
        frequency = 10 ** (2 * (x - 2297.921562) / (2297.921562 - 549.405937))
        overlap = 10 ** (-2 + 10 * (y - 1483.524375) / (1483.524375 - 477.9775))
        modes.append((n, f"{frequency:.11g}", f"{overlap:.11g}"))
    write_csv(
        out / "burkart-he10.csv", ("order", "omega_over_dynamical", "Q_abs"), modes
    )


def mesa(profiles, out):
    meta = []
    for number in PROFILE_NAMES:
        path = profiles / f"profile{number}.data"
        with path.open() as f:
            next(f)
            metadata = dict(
                zip(next(f).split(), map(float, next(f).split()), strict=True)
            )
            next(f)
            next(f)
            columns = next(f).split()
            use = [
                columns.index(s) for s in ("mass", "radius", "logRho", "csound", "h1")
            ]
            rows = [[float(v[i]) for i in use] for line in f if (v := line.split())]
        if len(rows) != int(metadata["num_zones"]):
            raise ValueError(f"Incomplete radial profile {number}")
        write_csv(
            out / f"mesa-{number}.csv",
            ("mass_solar", "face_radius_solar", "log_density_cgs", "sound_cm_s", "h1"),
            ([f"{v:.12g}" for v in row] for row in reversed(rows)),
        )
        meta.append(
            (
                number,
                int(metadata["model_number"]),
                metadata["Teff"],
                rows[0][0],
                metadata["photosphere_r"],
                hashlib.sha256(path.read_bytes()).hexdigest(),
            )
        )
    write_csv(
        out / "mesa-models.csv",
        (
            "profile",
            "model",
            "temperature_K",
            "mass_solar",
            "photosphere_solar",
            "raw_sha256",
        ),
        meta,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("corsico", "burkart", "profiles", "out"):
        parser.add_argument("--" + key, required=True, type=Path)
    opt = parser.parse_args()
    opt.out.mkdir(exist_ok=True, parents=True)
    radial_curves(page(opt.corsico, 15, PDF_SHA256, opt.out / "corsico15.svg"), opt.out)
    tracks = page(opt.corsico, 5, PDF_SHA256, opt.out / "corsico5.svg")
    line = points(tracks[269].get("d", ""))
    if len(line) != 1326:
        raise ValueError("Figure 3 mass track has changed")
    samples = [
        (
            10000 - 1000 * (x - 4065.351562) / (4561.132812 - 4065.351562),
            6 + 0.5 * (7328.398438 - y) / (7328.398438 - 6843.75),
        )
        for x, y in line
    ]
    write_csv(opt.out / "corsico-track.csv", ("temperature_K", "log_g"), samples)
    overlaps(page(opt.burkart, 9, BURKART_SHA, opt.out / "burkart9.svg"), opt.out)
    mesa(opt.profiles, opt.out)


if __name__ == "__main__":
    main()
