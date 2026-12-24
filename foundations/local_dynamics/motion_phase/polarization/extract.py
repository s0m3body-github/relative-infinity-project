"""Read both measured population traces from the authors' supplementary Fig. 1b."""

import argparse
import csv
import hashlib
from pathlib import Path

import pymupdf


def extract(pdf, output):
    digest = hashlib.sha256(pdf.read_bytes()).hexdigest()
    if digest != "27be3934ea23234c923d4acacd1fe26e60b47748124d18c774247c46ecf8ed27":
        raise ValueError("Use Figure1supp.pdf from arXiv:1807.03619v1 source.")
    with pymupdf.open(pdf) as doc:
        paths = doc[0].get_drawings()
    rows = []
    for q, top, bottom in [(0, 240, 349), (-1, 355, 463)]:
        bars = sorted(
            (
                d["rect"]
                for d in paths
                if 0.90 < (d["width"] or 0) < 0.94
                and d["rect"].width == 0
                and top < d["rect"].y0 < bottom
            ),
            key=lambda r: r.x0,
        )
        frame = [
            d["rect"]
            for d in paths
            if d["rect"].width > 275
            and d["rect"].height == 0
            and top < d["rect"].y0 < bottom
        ]
        assert len(bars) == 250 and len(frame) == 2
        upper, lower = sorted(frame, key=lambda r: r.y0)
        yscale = (lower.y0 - upper.y0) / 1.1  # axes run from -0.05 to 1.05
        for i, r in enumerate(bars, 1):
            ms = 1.02 * (r.x0 - upper.x0) / upper.width
            assert abs(ms - i * 0.004) < 0.00002
            center = (lower.y0 - (r.y0 + r.y1) / 2) / yscale - 0.05
            rows.append((q, i * 4, round(center, 6), round(r.height / (2 * yscale), 6)))
    output.parent.mkdir(parents=True, exist_ok=True)
    with output.open("w") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(("q", "pulse_us", "population", "figure_se"))
        w.writerows(rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument(
        "--out", type=Path, default=Path("build/polarization/traces.csv")
    )
    args = parser.parse_args()
    extract(args.pdf, args.out)
