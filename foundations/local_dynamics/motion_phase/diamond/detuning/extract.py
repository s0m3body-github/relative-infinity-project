"""Read the released Childress tables and measured Vetter figure markers."""

import argparse
import csv
import hashlib
import json
import re
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
API = "https://borealisdata.ca/api/"
DATASET = "datasets/:persistentId/versions/1.0?persistentId=doi:10.5683/SP3/DRTLGW"
FIGURE_SHA = "56965296d347e0f48666af335030f598c69272eb2a56a01fe279027323a7ace4"


def download(url, path):
    subprocess.run(
        ["curl", "-fsSL", "--retry", "2", "--max-time", "90", url, "-o", str(path)],
        check=True,
    )


def chevrons(folder, out):
    folder.mkdir(exist_ok=True, parents=True)
    metadata = folder / "version.json"
    if not metadata.exists():
        download(API + DATASET, metadata)
    version = json.loads(metadata.read_text())["data"]
    files = [
        f["dataFile"]
        for f in version["files"]
        if re.fullmatch(r"\d+degrees.csv", f["label"])
    ]

    def read(record):
        src = folder / record["filename"]
        if not src.exists():
            download(API + "access/datafile/" + str(record["id"]), src)
        assert hashlib.md5(src.read_bytes()).hexdigest() == record["md5"]
        freq, time, signal = np.loadtxt(
            src, delimiter=",", usecols=(1, 2, 3), skiprows=1
        ).T
        freqs = np.arange(2860000, 2880000, 500)
        times = np.arange(100, 30000, 30)
        np.testing.assert_array_equal(freq, np.repeat(freqs, len(times)))
        np.testing.assert_array_equal(time, np.tile(times, len(freqs)))
        angle = int(record["filename"].split("degrees")[0])
        return (angle if angle <= 135 else angle - 360), signal.reshape(
            len(freqs), len(times)
        )

    with ThreadPoolExecutor(5) as pool:
        scans = sorted(pool.map(read, files), key=lambda entry: entry[0])
    assert len(scans) == 23
    np.savez_compressed(
        out,
        angle=[a for a, _ in scans],
        freq_khz=np.arange(2860000, 2880000, 500),
        pulse_ns=np.arange(100, 30000, 30),
        signal=np.stack([z for _, z in scans]),
    )


def vetter(pdf, out):
    import pymupdf

    assert hashlib.sha256(pdf.read_bytes()).hexdigest() == FIGURE_SHA
    page = pymupdf.open(pdf)[0]
    drawing = page.get_drawings()
    # Major ticks on the left panel, at 0 and 1 us, and 0 and 0.3 in fluorescence.
    x0, x1 = [drawing[i]["rect"].x0 for i in [2, 3]]
    y0, y1 = [drawing[i]["rect"].y0 for i in [18, 19]]
    shades = {
        (31, 119, 180): "standard",
        (255, 127, 14): "optimal",
        (44, 160, 44): "ldd",
    }
    points = {}
    bars = {}
    for g in drawing:
        color = tuple(round(255 * c) for c in (g["color"] or []))
        if color not in shades:
            continue
        r = g["rect"]
        x = (r.x0 + r.x1) / 2
        y = (r.y0 + r.y1) / 2
        if not x0 < x < 330:
            continue
        key = (shades[color], round((x - x0) / (x1 - x0), 5))
        if g["type"] == "fs" and len(g["items"]) == 8:
            points[key] = (y - y0) * 0.3 / (y1 - y0)
        if g["type"] == "s" and len(g["items"]) == 1 and r.width == 0:
            bars[key] = (r.height * 0.15 / (y0 - y1), (y - y0) * 0.3 / (y1 - y0))
    assert len(points) == len(bars) == 300
    with out.open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            ["protocol", "separation_us", "displayed_fluorescence", "plotted_error"]
        )
        for (key, val), (bar, (error, center)) in zip(
            sorted(points.items()), sorted(bars.items()), strict=True
        ):
            assert key[0] == bar[0] and abs(key[1] - bar[1]) < 2e-5
            assert abs(val - center) < 2e-6
            writer.writerow([*key, f"{val:.8f}", f"{error:.8f}" if error else ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["chevrons", "vetter"])
    parser.add_argument("source", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    {"chevrons": chevrons, "vetter": vetter}[args.kind](args.source, args.out)
