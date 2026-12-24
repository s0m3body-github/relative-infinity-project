"""Register Böhi's published population JPEG and the thesis's lower-power field map."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path

import pymupdf
from PIL import Image

from .extract import color_bins

# Column midpoint and dashed chip surface, in original JPEG pixels.
ORIGINS = {
    "plus_x": (989, 381),
    "minus_x": (271, 379),
    "pi_z": (630, 1129.5),
    "pi_y": (630, 754.5),
}
JPG_HASH = "151c8c9f50966b8c4a2634a50b0d48e63ebf9917803301e826ead920b6a852e6"
PDF_HASH = "9a595476398cffc187bc1ea4fe9a374bb7f5c70ea13bb368eb92b9a91ca91137"


def extract(jpeg, pdf, out):
    for path, expected in ((jpeg, JPG_HASH), (pdf, PDF_HASH)):
        if sha256(path.read_bytes()).hexdigest() != expected:
            raise ValueError(f"Source differs from the archived figure: {path}")
    gray = Image.open(jpeg).convert("L")
    assert gray.size == (1197, 1330)
    # Verify that linear decoding of the bar is adequate for the 0.02 stress test.
    for y in range(57, 202):
        if (y - 54) % 15 in (0, 1, 2, 13, 14):  # Printed tenth-division ticks.
            continue
        strip = list(gray.crop((1132, y, 1141, y + 1)).tobytes())
        assert abs(sum(strip) / (9 * 255) - (204 - y) / 150) < 0.02
    with pymupdf.open(pdf) as doc:
        raster = color_bins(doc, 1836, 1842)
        bbox = next(
            i["bbox"] for i in doc[113].get_image_info(xrefs=True) if i["xref"] == 1836
        )
    names = ["row", "col", "movie_bin", "movie_min", "movie_max"]
    for name in ORIGINS:
        names.extend([name, name + "_min", name + "_max"])
    shifts = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    names.extend(
        f"{prefix}_{i}_{j}" for prefix in ("field", "target") for i, j in shifts
    )
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as stream:
        w = csv.DictWriter(stream, names, lineterminator="\n")
        w.writeheader()
        for row in range(64, 85, 4):
            for col in range(34, 71, 4):
                x, z = 2.7 * (52 - col), 2.7 * (row - 52)
                # Fit printed axis ticks at -100 and +100 µm; zero at their midpoint.
                # For x the labels are horizontally centered. For z use text centers.
                px = (171.652 + 235.023) / 2 - x * (235.023 - 171.652) / 200
                py = (265.668 + 328.226) / 2 + z * (328.226 - 265.668) / 200
                c = int(105 * (px - bbox[0]) / (bbox[2] - bbox[0]))
                r = int(105 * (py - bbox[1]) / (bbox[3] - bbox[1]))
                bins = [
                    raster[105 * j + k]
                    for j in range(r - 1, r + 2)
                    for k in range(c - 1, c + 2)
                ]
                record = dict(
                    row=row,
                    col=col,
                    movie_bin=bins[4],
                    movie_min=min(bins),
                    movie_max=max(bins),
                )
                record.update(
                    {f"field_{i}_{j}": value for (i, j), value in zip(shifts, bins)}
                )
                for name, (x0, z0) in ORIGINS.items():
                    # 50 µm spans 39 display pixels. Mean 5 x 5, no interpolation.
                    h, v = round(x0 - 39 * x / 50), round(z0 + 39 * z / 50)
                    sums = [
                        sum(
                            gray.crop(
                                (h + i - 2, v + j - 2, h + i + 3, v + j + 3)
                            ).tobytes()
                        )
                        for j in (-2, 0, 2)
                        for i in (-2, 0, 2)
                    ]
                    record[name] = sums[4]
                    record[name + "_min"], record[name + "_max"] = min(sums), max(sums)
                    if name == "pi_z":
                        record.update(
                            {
                                f"target_{i}_{j}": value
                                for (i, j), value in zip(shifts, sums)
                            }
                        )
                w.writerow(record)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("jpeg", type=Path)
    p.add_argument("pdf", type=Path)
    p.add_argument(
        "--out", type=Path, default=Path("build/chip-population/readings.csv")
    )
    args = p.parse_args()
    extract(args.jpeg, args.pdf, args.out)
