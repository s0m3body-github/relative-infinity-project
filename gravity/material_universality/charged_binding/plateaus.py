"""Read separated frequency plateaus from the authors' embedded Fig. 1 raster."""

import argparse
import csv
from pathlib import Path
from statistics import median

from PIL import Image

WINDOWS = [
    (1, "early", 129, 168, 60, 97),
    (1, "late", 296, 365, 12, 60),
    (2, "early", 494, 530, 334, 369),
    (2, "late", 1130, 1198, 12, 65),
    (3, "early", 1309, 1335, 90, 151),
    (3, "late", 1460, 1588, 15, 84),
]


def extract(path):
    with Image.open(path) as image:
        if image.size != (1600, 430):
            raise ValueError("Expected the embedded 1600 by 430 Fig. 1 raster")
        gray = image.convert("L")

    def tick(lo, hi):
        return median(
            y
            for y in range(lo, hi)
            if sum(gray.getpixel((x, y)) < 100 for x in range(110, 120)) >= 8
        )

    zero, ten = tick(315, 342), tick(12, 33)

    def ordinate(y):
        return 10 * (zero - y) / (zero - ten)

    records = []
    for ion, period, x0, x1, y0, y1 in WINDOWS:
        columns = [
            [y for y in range(y0, y1 + 1) if gray.getpixel((x, y)) < 100]
            for x in range(x0, x1 + 1)
        ]
        active = [c for c in columns if c]
        top = min(c[0] for c in active)
        bottom = max(c[-1] for c in active)
        assert y0 < top <= bottom < y1
        typical = median((c[0] + c[-1]) / 2 for c in active)
        records.append(
            {
                "ion": ion,
                "period": period,
                "x0": x0,
                "x1": x1,
                "y0": y0,
                "y1": y1,
                "y_zero": zero,
                "y_ten": ten,
                "center": ordinate(typical),
                "low": ordinate(bottom),
                "high": ordinate(top),
            }
        )
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("image", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    data = extract(args.image)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with args.out.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=data[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(data)
