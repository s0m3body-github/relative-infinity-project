"""Reduce the embedded Fig. 2 raster. Requires Pillow only for re-extraction."""

import csv
import hashlib
import sys
from pathlib import Path
from statistics import median

from PIL import Image


def extract(image):
    # Coordinates in the original 1020 by 1102 raster, x right and y down.
    if image.size != (1020, 1102):
        raise ValueError("Expected the embedded Fig. 2 image at its native scale")
    for phase, top, bottom, scale in [
        (1, 361, 574, 208),
        (0, 586, 800, 209),
        (-1, 811, 1025, 206),
    ]:
        for t in (100, 200):
            x = round(111 + 0.5875 * t)
            red, green = [], []
            for col in range(x - 1, x + 2):
                for y in range(top, bottom):
                    r, g, b = image.getpixel((col, y))
                    if r > 140 and max(g, b) < 90:
                        red.append(y)
                    if g > r + 45 and g > b + 40:
                        green.append(y)
            if not red or not green:
                raise ValueError("A required trace is obscured")
            # Only the difference is scored, so the vertical zero cancels.
            center = (median(red) - median(green)) / scale
            # Allow one pixel in each vertical pick and two in the axis span.
            corners = [
                (v + margin) / (scale + shift)
                for v in (min(red) - max(green), max(red) - min(green))
                for margin in (-2, 2)
                for shift in (-2, 2)
            ]
            yield {
                "phase": phase,
                "time_ns": t,
                "x_px": x,
                "red_y": median(red),
                "green_y": median(green),
                "pixels_per_unit": scale,
                "contrast": f"{center:.6f}",
                "graphic_low": f"{min(corners):.6f}",
                "graphic_high": f"{max(corners):.6f}",
            }


if __name__ == "__main__":
    source = Path(sys.argv[1])
    im = Image.open(source).convert("RGB")
    if (
        hashlib.sha256(im.tobytes()).hexdigest()
        != "8ff5e8887a23aed73009c8daf5fe2da325dc316e10ea48b0ae1ec72a6e0728b6"
    ):
        raise ValueError("Different source pixels; verify axes and colors first")
    data = list(extract(im))
    writer = csv.DictWriter(sys.stdout, fieldnames=data[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(data)
