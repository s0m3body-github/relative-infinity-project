"""Recover Crowley et al. Fig. 5 markers from the original embedded print image."""

import argparse
import csv
import hashlib
from io import BytesIO
from pathlib import Path

import numpy as np
import pymupdf
from PIL import Image

PDF_SHA256 = "4c8d8f76c164461a95907c655856695099d9b27fe889a34bc62ab9918dbb8c44"


def marker_centers(ink, top, circle):
    y0 = 20 if top else 373
    height, width = 218, 620
    scores = np.zeros((height, width))
    for radius in (9.5, 10, 10.5) if circle else (9,):
        if circle:
            phi = np.arange(80) * (2 * np.pi / 80)
            offsets = list(zip(radius * np.cos(phi), radius * np.sin(phi), strict=True))
        else:
            offsets = [(0, j) for j in range(-9, 10)] + [(j, 0) for j in range(-9, 10)]
        for dx in (0, 0.5):
            for dy in (0, 0.5):
                score = np.zeros_like(scores)
                for ox, oy in offsets:
                    x, y = round(118 + ox + dx), round(y0 + oy + dy)
                    score += ink[y : y + height, x : x + width]
                scores = np.maximum(scores, score / len(offsets))
    centers = []
    while scores.max() > 0.82:
        iy, ix = np.unravel_index(scores.argmax(), scores.shape)
        scores[max(iy - 6, 0) : iy + 7, max(ix - 6, 0) : ix + 7] = 0
        centers.append((int(118 + ix), int(y0 + iy)))
    return sorted(centers)


def extract(pdf, out):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_SHA256:
        raise ValueError("Use the NIST publication PDF 1914.")
    with pymupdf.open(pdf) as doc:
        (xref,) = [img[0] for img in doc[3].get_images() if img[2:4] == (750, 707)]
        data = doc.extract_image(xref)["image"]
    ink = 1 - np.asarray(Image.open(BytesIO(data)).convert("L"), dtype=float) / 255
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w") as dest:
        w = csv.writer(dest, lineterminator="\n")
        w.writerow(
            ("height_cm", "power_axis_px", "fraction_axis_px", "time_power_axis_px")
        )
        for height, circle, count in ((32, True, 44), (45, False, 22)):
            top = marker_centers(ink, True, circle)
            bottom = marker_centers(ink, False, circle)
            assert len(top) == len(bottom) == count
            for (x, y), (xt, yt) in zip(top, bottom, strict=True):
                assert 352 <= yt - y <= 355
                w.writerow((height, x, y, xt))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument(
        "--out", type=Path, default=Path("build/caesium-coupling/fountain.csv")
    )
    a = p.parse_args()
    extract(a.pdf, a.out)
