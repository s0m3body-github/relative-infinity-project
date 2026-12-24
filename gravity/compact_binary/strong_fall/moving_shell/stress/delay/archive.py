"""Recover the timing solution and the published Galactic correction bands."""

import argparse
from bisect import bisect_right
from concurrent.futures import ThreadPoolExecutor
import csv
from hashlib import md5, sha256
import json
from pathlib import Path
import re
import subprocess
import tarfile
from urllib.request import urlopen
import xml.etree.ElementTree as ET

from ..spectra import galaxy


def download(url, dest):
    if not dest.exists():
        with urlopen(url, timeout=90) as reply:
            dest.write_bytes(reply.read())
    return dest.read_bytes()


def write_table(path, header, rows):
    with path.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def interpolate(xs, ys, x):
    if x < xs[0] - 0.001 or x > xs[-1] + 0.001:
        raise ValueError("Outside the plotted distance interval")
    i = max(0, min(len(xs) - 2, bisect_right(xs, x) - 1))
    w = (x - xs[i]) / (xs[i + 1] - xs[i])
    return ys[i] + w * (ys[i + 1] - ys[i])


def extract_figure(out):
    archive = out / "j1757-src.tar"
    download("https://arxiv.org/src/2606.23926v2", archive)
    with tarfile.open(archive, "r:*") as package:
        (out / "fig8.pdf").write_bytes(
            package.extractfile("Figures/fig_PbdotExs.pdf").read()
        )
    subprocess.run(
        ["pdftocairo", "-svg", out / "fig8.pdf", out / "fig8.svg"], check=True
    )
    paths = [
        el
        for el in ET.parse(out / "fig8.svg").iter()
        if el.tag.endswith("path") and el.get("stroke")
    ]

    def points(path):
        vals = list(map(float, re.findall(r"-?\d+(?:\.\d+)?", path.get("d"))))
        return list(zip(vals[::2], vals[1::2], strict=True))

    grid = [
        points(p)
        for p in paths
        if p.get("stroke", "").startswith("rgb(69.") and len(points(p)) == 2
    ]
    xt = sorted(a[0] for a, b in grid if a[0] == b[0])
    yt = sorted(a[1] for a, b in grid if a[1] == b[1])
    if len(xt) != 11 or len(yt) != 6:
        raise ValueError("Figure 8 grid changed")
    x0, xscale, y0, yscale = xt[0], (xt[-1] - xt[0]) / 20, yt[3], (yt[-1] - yt[0]) / 50

    def calibrate(path):
        return [((x - x0) / xscale, (y - y0) / yscale) for x, y in points(path)]

    cols = {}
    for model, rgb in (
        ("mcmillan", "rgb(100%, 0%, 0%)"),
        ("irrgang", "rgb(100%, 64.704895%, 0%)"),
    ):
        strokes = [p for p in paths if p.get("stroke") == rgb]
        (line,) = [p for p in strokes if p.get("stroke-width") == "0.5"]
        (band,) = [p for p in strokes if p.get("stroke-width") == "1"]
        mid = calibrate(line)
        polygon = calibrate(band)
        end = max(range(len(polygon)), key=lambda i: polygon[i][0])
        sides = (mid, polygon[1 : end + 1], list(reversed(polygon[end + 1 :])))
        columns = [list(zip(*side, strict=True)) for side in sides]
        if any(any(b <= a for a, b in zip(xs, xs[1:])) for xs, ys in columns):
            raise ValueError("Nonmonotone plotted curve")
        cols[model] = [
            tuple(interpolate(xs, ys, i / 20) for xs, ys in columns) for i in range(401)
        ]
    dm = sorted(
        calibrate(p)[0][0]
        for p in paths
        if p.get("stroke") in ("rgb(0%, 0%, 100%)", "rgb(50.195312%, 0%, 50.195312%)")
        and len(points(p)) == 2
        and points(p)[0][0] == points(p)[1][0]
    )
    if len(dm) != 3:
        raise ValueError("Expected three dispersion distance markers")
    write_table(
        out / "figure8.csv",
        ["kpc", *(m + "_" + k for m in cols for k in ("median", "low", "high"))],
        (
            [i / 20, *(round(v, 5) for m in cols for v in cols[m][i])]
            for i in range(401)
        ),
    )
    return dict(zip(("NE2001", "NE2025", "YMW16"), dm, strict=True))


def timing_archive(out):
    folder = out / "b1913-raw"
    folder.mkdir(exist_ok=True)
    api = "https://zenodo.org/api/records/54764"
    inventory = json.loads(download(api, out / "b1913-archive.json"))["files"]

    def recover(entry):
        name = entry["key"]
        data = download(entry["links"]["self"], folder / name)
        if (
            entry["checksum"] != "md5:" + md5(data).hexdigest()
            or len(data) != entry["size"]
        ):
            raise ValueError("Archived bytes disagree for " + name)
        return name, len(data), sha256(data).hexdigest()

    with ThreadPoolExecutor(5) as pool:
        files = sorted(pool.map(recover, inventory))
    write_table(out / "b1913-manifest.csv", ["file", "bytes", "sha256"], files)
    solution = (folder / "1913.WeisbergHuang.in").read_text().splitlines()
    fields = {"PB", "E", "OMDOT", "GAMMA", "PBDOT", "NTOA"}
    params = {a[0]: a[1:] for l in solution if (a := l.split()) and a[0] in fields}
    includes = [l.split()[1] for l in solution if l.startswith("INCLUDE ")]
    if {r[0] for r in files} != set(includes) | {"ReadMe.txt", "1913.WeisbergHuang.in"}:
        raise ValueError("The published timing solution and file inventory disagree")
    return {
        "parameters": params,
        "arrival_files": len(includes),
        "archive_files": len(files),
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    out = args.out
    out.mkdir(parents=True, exist_ok=True)
    result = timing_archive(out)
    result["dispersion_kpc"] = extract_figure(out)
    for name in ("j1757-src.tar", "fig8.pdf", "b1913-manifest.csv"):
        result[name + "_sha256"] = sha256((out / name).read_bytes()).hexdigest()
    galaxy.table(out, 9.96610, 2.87698, 0.183537823671 * 86400, max_distance_kpc=20)
    (out / "archive.json").write_text(json.dumps(result, indent=2) + "\n")


if __name__ == "__main__":
    main()
