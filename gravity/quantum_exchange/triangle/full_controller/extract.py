"""Read the bright data marks in Roushan et al., supplementary Fig. S3."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np
from PIL import Image


def extract(path, fit=False):
    im = Image.open(path).convert("RGB")
    if (
        hashlib.sha256(im.tobytes()).hexdigest()
        != "95e4342a6ffecdb69c1a0bf90c92e199996525a927f95c760291f8e23d94e8e6"
    ):
        raise ValueError("Check source pixels and axes")
    rgb = np.asarray(im, dtype=int)
    colors = [(80, 201, 243), (239, 66, 64), (169, 208, 65)]
    if fit:
        colors = [(69, 104, 177), (191, 28, 35), (9, 94, 43)]
    for site, color in enumerate(colors, 1):
        distance = np.max(np.abs(rgb - np.array(color)), axis=2)
        for x in range(116, 780):
            ys = np.flatnonzero(distance[11:395, x] <= 18) + 11
            if len(ys):
                yield (
                    x - 116,
                    site,
                    len(ys),
                    (395.5 - np.median(ys)) / 385.5,
                    (395.5 - max(ys) - 1) / 385.5,
                    (395.5 - min(ys) + 1) / 385.5,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image", type=Path)
    parser.add_argument(
        "--fit", action="store_true", help="Extract the darker published fit"
    )
    args = parser.parse_args()
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        (
            "column",
            "site",
            "fit_pixels" if args.fit else "bright_pixels",
            "population",
            "graphic_low",
            "graphic_high",
        )
    )
    for col, site, n, p, lo, hi in extract(args.image, args.fit):
        w.writerow((col, site, n, f"{p:.6f}", f"{lo:.6f}", f"{hi:.6f}"))
