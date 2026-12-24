"""Decode the v2 PDF figure at native resolution. Requires PyMuPDF and Pillow."""

import argparse
import csv
import hashlib
from fractions import Fraction as F
from io import BytesIO

import pymupdf
from PIL import Image, ImageOps

from .model import DISPLAY, HERE, LABELS, ideal

PDF_HASH = "993294bce9e2b902753edc70a376237f6646dd810505adc42de8a9b6db415993"
# The scale in Fig. 4 ascends black -> blue -> white. Allow four channel
# levels on its two 255-level ramps for palette binning and tick placement.


def decode(rgb):
    r, g, b = rgb
    if r != g or (r and b != 255):
        raise ValueError(f"Outside the Fig. 4 projection scale: {rgb}")
    return F(b + r, 510)


def bar(im, row, j):
    # Fig. 4c right-axis 0 and 1 tick centres in source pixels.
    zero, one, first_x = ((1146, 389, 469), (2022, 1266, 476))[row]
    x = first_x + round(j * 182.55)
    # A zero-height bar can be covered by the horizontal axis line.
    y = next(y for y in range(one - 12, zero + 1) if max(im.getpixel((x, y))) < 50)
    return max(F(0), F(zero - y, zero - one))


def extract(pdf, destination):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != PDF_HASH:
        raise ValueError("Expected the pinned arXiv v2 PDF")
    with pymupdf.open(pdf) as doc:
        def im(xref):
            return Image.open(BytesIO(doc.extract_image(xref)["image"])).convert("RGB")
        observed, reference, scale = map(im, (304, 310, 315))
        bars = ImageOps.flip(im(303))
        for y in range(11, 590):
            assert abs(decode(scale.getpixel((20, y))) - F(y-10, 580)) < DISPLAY
        with destination.open("w", newline="") as out:
            writer = csv.writer(out, lineterminator="\n")
            writer.writerow(("preparation", "probe", "red", "green", "blue", "probability",
                             "figure4b", "figure4c_bar"))
            for i, prep in enumerate(LABELS):
                for j, probe in enumerate(LABELS):
                    # PDF placement flips all source rasters vertically.
                    x = round(25 + 42.3*j)
                    rgb = observed.getpixel((x, round(593 - 43.55*i)))
                    ref = decode(reference.getpixel((x, round(592 - 43.6*i))))
                    assert abs(ref - ideal(prep, probe)) <= DISPLAY, (prep, probe, ref)
                    cross = bar(bars, ("Z3", "Y3+").index(prep), j) if prep in ("Z3", "Y3+") else ""
                    writer.writerow((prep, probe, *rgb, decode(rgb), ref, cross))


if __name__ == "__main__":
    from pathlib import Path
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "projections.csv")
    args = p.parse_args()
    extract(args.pdf, args.out)
