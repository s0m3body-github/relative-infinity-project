"""Independent thermal-mixture transfer for Cottet et al. Fig. 2b with zero demon photons."""

import argparse
import csv
import hashlib
import math
import subprocess
import tempfile
from pathlib import Path
from xml.etree import ElementTree

from .extract import HERE, NUMBER

HASH = "b66b1f0bfdae3141cfa0123a92647af39146ea46970a07158285d5b26987b146"
COLORS = {
    "rgb(32.156372%, 70.196533%, 85.098267%)": "cold",
    "rgb(88.235474%, 61.177063%, 14.117432%)": "middle",
    "rgb(92.156982%, 38.430786%, 20.783997%)": "hot",
}


def extract(pdf, target):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected the authors' arXiv:1702.05161 PDF")
    with tempfile.TemporaryDirectory() as d:
        svg = Path(d) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "3", "-l", "3", "-svg", pdf, svg], check=True
        )
        paths = ElementTree.parse(svg).findall(".//{*}path")
    records = {}
    # Each error-bar group contains 14 sets of two caps and a vertical stem.
    # All three series share the same x coordinates. Retain center and half-width.
    for p in paths:
        branch = COLORS.get(p.get("stroke"))
        if not branch or p.get("d", "").count("M ") != 42:
            continue
        a, _, _, b, tx, ty = map(float, NUMBER.findall(p.get("transform")))
        if ty < 440:
            continue
        stems = []
        for segment in p.get("d").split("M ")[1:]:
            x, y, x2, y2 = map(float, NUMBER.findall(segment))
            if abs(x - x2) > 0.02:
                continue
            center = ty + b * (y + y2) / 2
            stems.append(
                (
                    tx + a * x,
                    (505.408640 - center) * 8 / (564.579372 - 505.408640),
                    abs(b * (y2 - y)) * 4 / (564.579372 - 505.408640),
                )
            )
        if len(stems) != 14 or branch in records:
            raise ValueError("Invalid bar count")
        records[branch] = sorted(stems)
    with target.open("w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(
            ("sample", "cold", "cold_bar", "middle", "middle_bar", "hot", "hot_bar")
        )
        for j, group in enumerate(
            zip(*(records[k] for k in ("cold", "middle", "hot")), strict=True)
        ):
            xs = [g[0] for g in group]
            if max(xs) - min(xs) > 0.02:
                raise ValueError("Preparation times differ")
            w.writerow((j, *(f"{v:.7f}" for _, y, h in group for v in (y, h))))


def mixture_weight(hot_temperature=math.inf):
    def population(temp):
        return 1 / (1 + math.exp(6.62607015e-34 * 7.09e9 / (1.380649e-23 * temp)))

    return (population(0.40) - population(0.17)) / (
        population(hot_temperature) - population(0.17)
    )


def comparison():
    with (HERE / "cottet_measurements.csv").open() as f:
        rows = list(csv.DictReader(f))
    results = []
    w = mixture_weight()
    for row in rows:
        cold, hot, obs = (float(row[k]) for k in ("cold", "hot", "middle"))
        pred = (1 - w) * cold + w * hot
        span = (
            float(row["middle_bar"])
            + (1 - w) * float(row["cold_bar"])
            + w * float(row["hot_bar"])
        )
        results.append(
            {
                "sample": int(row["sample"]),
                "observed": obs,
                "predicted": pred,
                "residual": pred - obs,
                "summed_halfwidth": span,
                "prediction_at_8K": cold + mixture_weight(8) * (hot - cold),
            }
        )
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", type=Path, help="Regenerate the calibrated input table")
    args = p.parse_args()
    if args.pdf:
        extract(args.pdf, HERE / "cottet_measurements.csv")
    from .analyse import rms, write

    results = comparison()
    write("cottet_transfer.csv", results)
    print(
        "hot fraction",
        mixture_weight(),
        mixture_weight(8),
        "RMSE",
        rms(r["residual"] for r in results),
        "overlap",
        sum(abs(r["residual"]) <= r["summed_halfwidth"] for r in results),
        "of",
        len(results),
    )
