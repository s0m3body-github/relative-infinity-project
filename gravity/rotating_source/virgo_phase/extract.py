"""Recover signed phase traces and statistical error caps from the authors' vector figures."""

import argparse
import csv
import hashlib
import tarfile
from pathlib import Path

import pymupdf

FIGURES = (
    (
        "plotFreqAll24marNCalOnly.pdf",
        "c620f2b9f3d82d7363c511e07222f39ad717a8d9b849d906139222f49e574fde",
        ((200, 201, "near"), (242, 243, "far")),
    ),
    (
        "plotFreqAll24mar_rescaled.pdf",
        "f49a351f09380b20a7846934ac7c80d351b5a03c5f0b35a49607f0c335f60803",
        ((254, 254, "photon"),),
    ),
)


def recover(content, series):
    pdf = pymupdf.open(stream=content, filetype="pdf")
    page = pdf[0]
    matrix = page.rotation_matrix
    paths = page.get_drawings()
    # Long dashed lines of the right-hand panel are calibrated axis ticks.
    grid = [d["rect"] * matrix for d in paths if d["dashes"] and "1 2" in d["dashes"]]
    xs = sorted(
        {
            round(r.x0, 4)
            for r in grid
            if r.x0 > 315 and r.height > 90 and r.width < 0.01
        }
    )
    ys = sorted(
        {
            round(r.y0, 4)
            for r in grid
            if r.x0 > 315 and r.width > 210 and r.height < 0.01
        }
    )
    assert len(xs) >= 10 and len(ys) == 8
    sy = 70 / (ys[-1] - ys[0])  # top +40 mrad, bottom -30 mrad
    yzero = ys[0] + 40 / sy
    # Statistical caps are drawn only when the error extends beyond the marker.
    caps = []
    for d in paths:
        rect = d["rect"] * matrix
        if (
            d["type"] == "s"
            and len(d["items"]) == 1
            and 1 < rect.width < 1.6
            and rect.height < 0.001
        ):
            caps.append(((rect.x0 + rect.x1) / 2, rect.y0))
    records = []
    for first, last, name in series:
        for i in range(first, last + 1):
            items = paths[i]["items"]
            stride = 2 if name == "photon" else 3
            for j in range(0, len(items), stride):
                group = items[j : j + stride]
                p = group[0][1] * matrix
                q = group[0][-1] * matrix
                x = (p.x + q.x) / 2
                if name == "photon":
                    y = p.y
                    radius = (q.x - p.x) / 2
                else:
                    tip = group[1][-1] * matrix
                    y = (p.y + tip.y) / 2
                    radius = abs(p.y - tip.y) / 2
                # Other scans of the same frequency may have different vertical locations.
                # A genuine pair of caps is symmetric around the plotted centre.
                above = [
                    y - cy
                    for cx, cy in caps
                    if abs(cx - x) < 0.012 and cy < y - radius + 0.04
                ]
                below = [
                    cy - y
                    for cx, cy in caps
                    if abs(cx - x) < 0.012 and cy > y + radius - 0.04
                ]
                pairs = [
                    (u + v) / 2 for u in above for v in below if abs(u - v) < 0.025
                ]
                if pairs and len(pairs) != 1:
                    raise ValueError(f"Ambiguous error bars at {x},{y}")
                freq = 10 * 10 ** ((x - xs[0]) / (xs[9] - xs[0]))
                records.append(
                    (
                        name,
                        round(freq, 3),
                        round((yzero - y) * sy, 4),
                        round((pairs[0] if pairs else radius) * sy + 0.005, 4),
                        "visible" if pairs else "marker upper bound",
                    )
                )
    return records


def extract(archive, out):
    records = []
    with tarfile.open(archive) as tar:
        for filename, digest, series in FIGURES:
            pdf = tar.extractfile(filename).read()
            if hashlib.sha256(pdf).hexdigest() != digest:
                raise ValueError(filename)
            records.extend(recover(pdf, series))
    with out.open("w", newline="") as file:
        w = csv.writer(file, lineterminator="\n")
        w.writerow(("source", "Hz", "phase_mrad", "stat_sd_upper_mrad", "error_bar"))
        w.writerows(sorted(records))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    a = p.parse_args()
    extract(a.archive, a.out)
