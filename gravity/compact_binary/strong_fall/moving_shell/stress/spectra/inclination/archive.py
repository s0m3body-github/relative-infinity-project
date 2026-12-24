"""Rebuild the reduced radio data from the public vector figures and MeerKAT archive."""

import argparse
import csv
import hashlib
import re
import shutil
import subprocess
import tarfile
import tempfile
import urllib.request
import xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path

PAPER = "https://arxiv.org/pdf/1304.6875"
CENSUS = "https://zenodo.org/records/5347875/files/census_profs.tar.gz?download=1"
PROFILE = "J0348+0432_tot_1024.T8ch"
SVG_PATH = "{http://www.w3.org/2000/svg}path"
COLORS = {
    "rgb(66.992188%, 66.992188%, 66.992188%)": "Arecibo",
    "rgb(100%, 0%, 0%)": "GBT",
    "rgb(0%, 0%, 100%)": "Effelsberg",
}
COUNTS = {"Arecibo": 7773, "GBT": 169, "Effelsberg": 179}


def checked_file(path, url, algorithm, digest):
    if path.exists():
        with path.open("rb") as file:
            if hashlib.file_digest(file, algorithm).hexdigest() == digest:
                return
    with tempfile.TemporaryDirectory(dir=path.parent) as tmp:
        pending = Path(tmp) / path.name
        with urllib.request.urlopen(url, timeout=120) as source, pending.open(
            "wb"
        ) as target:
            shutil.copyfileobj(source, target)
        with pending.open("rb") as file:
            if hashlib.file_digest(file, algorithm).hexdigest() != digest:
                raise ValueError(f"Checksum mismatch for {path}")
        pending.replace(path)


def line(path):
    match = re.fullmatch(
        r"M ([\d.-]+) ([\d.-]+) L ([\d.-]+) ([\d.-]+)\s*", path.get("d", "")
    )
    if match:
        return tuple(map(float, match.groups()))


def angles(paths):
    rows = []
    for j in range(209, 333, 4):
        x, y, x1, high = line(paths[j])
        x2, y2, x3, low = line(paths[j + 2])
        assert x == x1 == x2 == x3 and y == y2 and low < y < high
        rows.append(
            (
                360 * (x - 0.150001) / (0.900003 - 0.150001),
                210 * (y - 0.202293) / (0.476892 - 0.202293),
                105 * (high - low) / (0.476892 - 0.202293),
            )
        )
    return rows


def timing(paths):
    panels = {"phase": [], "epoch": []}
    zeroes = Counter()
    symbols = defaultdict(list)
    for path in paths:
        t = path.get("transform", "")
        name = COLORS.get(path.get("stroke"))
        d = path.get("d", "")
        if (
            name
            and d.count("C ") == 4
            and t.startswith(("matrix(0.072472,", "matrix(0.0723359,"))
        ):
            v = list(map(float, re.findall(r"[-.\d]+", d)))
            symbols[t, name].append((v[6], v[1]))
    indices = Counter()
    for path in paths:
        name = COLORS.get(path.get("stroke"))
        segment = line(path) if name else None
        if not segment:
            continue
        x, low, x1, high = segment
        if x != x1:
            continue
        transform = path.get("transform", "")
        if transform.startswith("matrix(0.072472,"):
            panel = "phase"
            coord = (x - 713.89) / (5613.58 - 713.89)
            origin, scale = 1359.87, (1921.13 - 798.60) / 200
        elif transform.startswith("matrix(0.0723359,"):
            panel = "epoch"
            coord = 55000 + (x - 1482.06) * 1000 / (4857.37 - 1482.06)
            origin, scale = 4196.98, (4759.29 - 3634.66) / 200
        else:
            continue
        index = indices[transform, name]
        cx, cy = symbols[transform, name][index]
        indices[transform, name] += 1
        assert abs(cx - x) < 0.1 and abs(cy - (low + high) / 2) < 1.50
        if low == high:
            assert panel == "phase" and abs(coord) < 1e-5 and abs(low - origin) < 0.02
            zeroes[name] += 1
            continue
        assert high > low
        panels[panel].append(
            (
                name,
                coord,
                (cy - origin) / scale,
                (high - low) / (2 * scale),
                ((low + high) / 2 - origin) / scale,
            )
        )
    assert zeroes == {name: 1 for name in COUNTS}
    for rows in panels.values():
        assert Counter(row[0] for row in rows) == COUNTS
    return panels


def write_csv(path, columns, rows):
    with path.open("w", newline="") as out:
        writer = csv.writer(out, lineterminator="\n")
        writer.writerow(columns)
        writer.writerows(
            [f"{v:.8f}" if isinstance(v, float) else v for v in row] for row in rows
        )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()
    base = opt.out
    base.mkdir(exist_ok=True, parents=True)
    checked_file(
        base / "antoniadis.pdf",
        PAPER,
        "sha256",
        "ff6401665f0b9c38d80240144c4c86350be95eb2b41d41913fce939996ac5b83",
    )
    checked_file(
        base / "census_profs.tar.gz", CENSUS, "md5", "a235352a95766d9abffb1c54aa97305b"
    )
    with tarfile.open(base / "census_profs.tar.gz", "r:gz") as archive:
        members = [m for m in archive.getmembers() if Path(m.name).name == PROFILE]
        assert len(members) == 1 and members[0].isfile()
        with archive.extractfile(members[0]) as src, (base / PROFILE).open("wb") as dst:
            shutil.copyfileobj(src, dst)
    for page, name in ((39, "eff"), (40, "arecibo")):
        target = base / (name + ".svg")
        subprocess.run(
            [
                "pdftocairo",
                "-f",
                str(page),
                "-l",
                str(page),
                "-svg",
                base / "antoniadis.pdf",
                target,
            ],
            check=True,
        )
        paths = list(ET.parse(target).iter(SVG_PATH))
        if page == 39:
            write_csv(
                base / "effelsberg-pa.csv",
                ("longitude_deg", "pa_deg", "sigma_deg"),
                angles(paths),
            )
        else:
            for panel, rows in timing(paths).items():
                label = "phase_cycles" if panel == "phase" else "approx_mjd"
                write_csv(
                    base / f"timing-{panel}.csv",
                    ("telescope", label, "residual_us", "sigma_us", "bar_mid_us"),
                    rows,
                )


if __name__ == "__main__":
    main()
