"""Decode native color bins from Böhi's Fig. 4.2.6 at registered chip positions."""

import argparse
import csv
import hashlib
from pathlib import Path
import re

import pymupdf


def color_bins(doc, xref, bar_xref):
    """Map the native image palette to the figure's ordered field bins."""
    bar = pymupdf.Pixmap(doc, bar_xref)
    assert (bar.width, bar.height, bar.n) == (1, 64, 3)
    scale = [bar.samples[i : i + 3] for i in range(0, 192, 3)][::-1]
    space = int(doc.xref_get_key(xref, "ColorSpace")[1].split()[0])
    description = doc.xref_object(space)
    ref = re.search(r"(\d+) 0 R \]", description)
    palette = (
        doc.xref_stream(int(ref[1]))
        if ref
        else bytes.fromhex(re.search(r"<([0-9A-Fa-f]+)>", description)[1])
    )
    lookup = bytes(scale.index(palette[j : j + 3]) for j in range(0, len(palette), 3))
    pix = pymupdf.Pixmap(doc, xref)
    assert (pix.width, pix.height, pix.n) == (105, 105, 1)
    return bytes(lookup[k] for k in pix.samples)


def extract(pdf, out):
    if (
        hashlib.sha256(pdf.read_bytes()).hexdigest()
        != "9a595476398cffc187bc1ea4fe9a374bb7f5c70ea13bb368eb92b9a91ca91137"
    ):
        raise ValueError("Use the LMU repository thesis PDF dated September 2010.")
    with pymupdf.open(pdf) as doc:
        images = [i for i in doc[115].get_image_info(xrefs=True) if i["width"] == 105]
        assert len(images) == 8
        # Group by PDF row explicitly because the placed panels have sub-point offsets.
        top = sorted(
            (i for i in images if i["bbox"][1] < 300), key=lambda i: i["bbox"][0]
        )
        bottom = sorted(
            (i for i in images if i["bbox"][1] > 300), key=lambda i: i["bbox"][0]
        )
        assert len(top) == len(bottom) == 4
        rasters = [color_bins(doc, image["xref"], 4239) for image in (*top, bottom[-1])]
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(
            ("row", "col", "plus_x", "minus_x", "pi_z", "pi_y", "normalized_difference")
        )
        for row in range(64, 85):
            for col in range(34, 71):
                writer.writerow((row, col, *(r[105 * row + col] for r in rasters)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pdf", type=Path)
    parser.add_argument(
        "--out", type=Path, default=Path("build/rubidium-chip/map_bins.csv")
    )
    args = parser.parse_args()
    extract(args.pdf, args.out)
