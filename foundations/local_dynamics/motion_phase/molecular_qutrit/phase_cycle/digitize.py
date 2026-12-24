"""Recover Fig. 4b markers and conservative visible interval envelopes from the authors' PNG."""

import argparse
from hashlib import sha256
from pathlib import Path
import numpy as np
from PIL import Image
from scipy.ndimage import convolve
from ..broadening.study import write

HASH = "19fe302e24e13dc58f76abf7bc979954e6f46199339bd6df25fd62dda8f071fa"


def scan(path):
    if sha256(path.read_bytes()).hexdigest() != HASH:
        raise ValueError("Expected Fallek et al. arXiv v2 RamseyFringe.png")
    im = np.array(Image.open(path).convert("RGB"))
    # Tick intersections. Pixel index increases downwards.
    ticks = np.flatnonzero(im[406, 80:625, 0] < 100) + 80
    yticks = np.flatnonzero(im[:405, 80, 0] < 100)
    scale, origin = np.polyfit(np.arange(6), ticks, 1)
    if list(yticks) != [53, 121, 189, 257, 325, 393]:
        raise ValueError("Changed vertical axis")
    yy, xx = np.ogrid[-4:5, -4:5]
    disk = yy * yy + xx * xx <= 17
    rows = []
    for run, c in [("delay", 0), ("transport", 2)]:
        mask = (im[:, :, c] == 255) & (im[:, :, 1] < 50) & (im[:, :, 2 - c] < 50)
        overlap = convolve(mask.astype("uint8"), disk.astype("uint8"))
        for i in range(51):
            xguess = round(108 + i * (600 - 108) / 50)
            roi = overlap[45:394, xguess - 2 : xguess + 3].copy()
            if xguess < 260:
                roi[265:349] = 0  # legend
            iy, ix = np.nonzero(roi == roi.max())
            y = float(np.median(iy)) + 45
            x = float(np.median(ix)) + xguess - 2
            # At crossings the other colour may cover part of the central stroke.
            # Enclose the marker even where it hides the statistical error bar.
            top, bottom = int(np.floor(y - 4)), int(np.ceil(y + 4))
            for col in range(round(x) - 1, round(x) + 2):
                k = round(y)
                if not mask[k, col]:
                    continue
                while k > 44 and mask[k - 1, col]:
                    k -= 1
                top = min(top, k)
                k = round(y)
                while k < 399 and mask[k + 1, col]:
                    k += 1
                bottom = max(bottom, k)
            rows.append(
                dict(
                    run=run,
                    index=i,
                    x_pixel=x,
                    y_pixel=y,
                    phase_rad=(x - origin) / scale,
                    population=(393 - y) / 340,
                    envelope_lower=max(0, (393 - bottom - 1) / 340),
                    envelope_upper=min(1, (393 - top + 1) / 340),
                    disk_pixels=int(roi.max()),
                )
            )
    return rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--png", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    write(a.out, scan(a.png))
