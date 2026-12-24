"""Recover the four mass-to-distance densities from the source PDF of Liepold et al., Fig. 6."""

import argparse
import csv
import hashlib
import re
import subprocess
import tarfile
import urllib.request
from itertools import pairwise
from pathlib import Path
from xml.etree import ElementTree

SOURCE = "https://arxiv.org/src/2611.05486v1"
MEMBER = "06_angular_size_posterior.pdf"
PDF_SHA = "197fbeae7e3419b62d3bc5c4001ca94622878773fe555595c8edb7a4d2b5c0d7"
SERIES = {
    "": "stellar",
    "6.3 2.1": "combined",
    "1.05 1.68": "2017",
    "5.25 1.89 1.05 1.89": "2018",
}


def extract(svg):
    def vertices(path):
        data = path.get("d", "")
        if not re.fullmatch(r"[ML0-9eE+.,\s-]+", data):
            raise ValueError("Expected a piecewise-linear plot")
        numbers = iter(
            map(float, re.findall(r"[-+]?(?:\d*\.\d+|\d+)(?:[eE][+-]?\d+)?", data))
        )
        return list(zip(numbers, numbers, strict=True))

    paths = [
        p
        for p in ElementTree.parse(svg)
        .getroot()
        .iter("{http://www.w3.org/2000/svg}path")
        if p.get("fill") == "none" and "transform" in p.attrib
    ]
    xticks, yticks = [], []
    for p in paths:
        if p.get("stroke-width") != "0.7":
            continue
        coords = vertices(p)
        if len(coords) != 2:
            continue
        (x, y), (xx, yy) = coords
        if x == xx and 197 < y < 199 and 3.4 < yy - y < 3.6:
            xticks.append(x)
        if y == yy and 46 < x < 47 and y > 190 and 3.4 < xx - x < 3.6:
            yticks.append(y)
    if len(xticks) != 6 or len(yticks) != 6:
        raise ValueError("Cannot identify the six published ticks on each axis")
    x0, x1 = min(xticks), max(xticks)
    y0, y1 = min(yticks), max(yticks)
    profiles = {}
    for p in paths:
        if len(p.get("d", "")) < 300:
            continue
        coords = vertices(p)
        if coords[0][1] < 190:
            continue
        key = SERIES[p.get("stroke-dasharray", "")]
        if key in profiles:
            raise ValueError("Duplicate density in the angular panel")
        profile = [
            (2.5 + (x - x0) * 2.5 / (x1 - x0), (y - y0) * 5 / (y1 - y0))
            for x, y in coords
        ]
        if min(d for _, d in profile) < -0.001 or any(
            a[0] >= b[0] for a, b in pairwise(profile)
        ):
            raise ValueError("Unexpected density or ordinate order")
        profiles[key] = [(x, max(d, 0)) for x, d in profile]
    if set(profiles) != set(SERIES.values()):
        raise ValueError("Missing curve")
    return profiles


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", required=True, type=Path)
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.archive.mkdir(parents=True, exist_ok=True)
    source = args.archive / "jwst-source.tar.gz"
    if not source.exists():
        with urllib.request.urlopen(SOURCE, timeout=60) as response:
            data = response.read()
        source.write_bytes(data)
    with tarfile.open(source) as bundle:
        pdf = bundle.extractfile(MEMBER).read()
    if hashlib.sha256(pdf).hexdigest() != PDF_SHA:
        raise ValueError("Different source figure")
    path = args.archive / "fig6.pdf"
    path.write_bytes(pdf)
    svg = args.archive / "fig6.svg"
    subprocess.run(["pdftocairo", "-svg", str(path), str(svg)], check=True)
    profiles = extract(svg)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as out:
        wr = csv.writer(out, lineterminator="\n")
        wr.writerow(("profile", "theta_microas", "density_per_microas"))
        for key in ("stellar", "combined", "2017", "2018"):
            wr.writerows((key, f"{x:.8f}", f"{d:.8f}") for x, d in profiles[key])


if __name__ == "__main__":
    main()
