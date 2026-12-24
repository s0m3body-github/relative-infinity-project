"""Digitize the nominal central lines of Roushan supplementary figure S2."""

import argparse
import csv
import hashlib
from pathlib import Path
import sys

import numpy as np
from PIL import Image


def readings(image):
    rgb = np.asarray(Image.open(image).convert("RGB"), dtype=np.uint8)
    if (
        hashlib.sha256(rgb.tobytes()).hexdigest()
        != "2f0e0bff9c4c2410c4e424d346f03c8fa040156e218175d9efb45489560f7da2"
    ):
        raise ValueError("Unexpected Fig. S2 native image")
    rgb = rgb.astype(float)
    positions = np.arange(392, 594)
    palette = np.median(rgb[positions, 757:768], axis=1)
    probs = (594 - positions) / (594 - 391)
    for panel, center in (("static", 248), ("modulated", 579)):
        for row in range(589, 245, -1):
            t = (594 - row) * 1500 / 361
            colors = rgb[row - 1 : row + 2, center - 2 : center + 3]
            diff = colors[:, :, None, :] - palette[None, None, :, :]
            dist = np.sum(diff**2, axis=-1)
            mapped = probs[dist.argmin(axis=-1)]
            yield (
                panel,
                row,
                t,
                float(np.median(mapped[1])),
                max(0.0, mapped.min() - 1 / 203),
                min(1.0, mapped.max() + 1 / 203),
                float(np.median(np.sqrt(dist[1].min(axis=-1)))),
            )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("image", type=Path)
    w = csv.writer(sys.stdout, lineterminator="\n")
    w.writerow(
        (
            "panel",
            "row",
            "ns",
            "population",
            "graphic_low",
            "graphic_high",
            "median_rgb_distance",
        )
    )
    w.writerows(readings(p.parse_args().image))
