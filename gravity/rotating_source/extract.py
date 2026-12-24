"""Reproduce the two panels of Hanford Fig. 5 from the authors' vector PDF."""

import argparse
import csv
import hashlib
import tarfile
from pathlib import Path

from .model import DATA

FIGURE = "all_data_+res.pdf"
DIGEST = "e79f98172b5675b1efdd8c01005db2c8ee258d43422a99373832512868fa8ab8"


def write_rows(path, rows):
    with path.open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def extract(archive, out):
    import pymupdf

    with tarfile.open(archive, "r:*") as collection:
        data = collection.extractfile(FIGURE).read()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("The PDF differs from the measured v2 vector figure")
    with pymupdf.open(stream=data, filetype="pdf") as doc:
        paths = doc[0].get_drawings()

    grid = [p["rect"] for p in paths if p["type"] == "s" and p["width"] == 0.5]
    xs = sorted({r.x0 for r in grid if r.width == 0})
    ys = sorted(r.y0 for r in grid if r.height == 0)
    if len(xs) != 5 or len(ys) != 10:
        raise ValueError(
            "Missing axis grid. The original shows five ticks on each scale."
        )

    def bars(red_channel, bottom=False):
        ygrid = ys[5:] if bottom else ys[:5]
        topval = 0.03 if bottom else 1.02
        scale = 0.04 / (ygrid[-1] - ygrid[0])
        points = []
        for path in paths:
            if (
                path["type"] != "s"
                or path["width"] != 1.5
                or round(path["color"][0], 2) != red_channel
            ):
                continue
            r = path["rect"]
            if r.width or r.height <= 20:  # the two legend bars are 16 points high
                continue
            frequency = 25 + 20 * (r.x0 - xs[0]) / (xs[-1] - xs[0])
            value = topval - ((r.y0 + r.y1) / 2 - ygrid[0]) * scale
            points.append((frequency, value, r.height * scale / 2))
        return points

    def take(points, expected):
        best = min(points, key=lambda row: abs(row[0] - expected))
        if abs(best[0] - expected) > 0.002:
            raise ValueError(f"No bar at the listed drive frequency {expected}")
        points.remove(best)
        return dict(value=f"{best[1]:.8f}", quoted=f"{best[2]:.8f}")

    g, p, differences = bars(0), bars(0.95), bars(0.84, True)
    upper, lower = [], []
    with (DATA / "runs.csv").open(newline="") as stream:
        for run in csv.DictReader(stream):
            number = int(run["run"])
            for h in (2, 3):
                for arm, points in (("gravity", g), ("optical", p)):
                    frequency = run[f"{arm}{h}_Hz"]
                    upper.append(
                        dict(
                            run=number,
                            harmonic=h,
                            arm=arm,
                            frequency_Hz=frequency,
                            **take(points, float(frequency)),
                        )
                    )
                if number % 2:
                    frequency = run[f"gravity{h}_Hz"]
                    lower.append(
                        dict(
                            pair=(number + 1) // 2,
                            harmonic=h,
                            frequency_Hz=frequency,
                            **take(differences, float(frequency)),
                        )
                    )
    if g or p or differences:
        raise ValueError("Unassigned force measurements in figure")
    out.mkdir(parents=True, exist_ok=True)
    write_rows(out / "arm_ratios.csv", upper)
    write_rows(out / "arm_differences.csv", lower)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    extract(args.archive, args.out)
