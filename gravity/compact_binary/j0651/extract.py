"""Recover the two printed tables and the vector timing/error bars of Hermes Fig. 3.6."""

import argparse
import csv
import hashlib
import re
import subprocess
from pathlib import Path

DIGEST = {
    "journal": "d28c07602e8279f9eadd24f4e77c40d99b568779c4ed2203abe7c4d7359ad8d0",
    "preprint": "a3b89922dfafe1335a6b3565f65d7e1aa4297e8b12a8ef6e9365dceb0c7c637a",
    "thesis": "76e2a485de6728aa236a6d1bf700ca8bb9aceea8da562c12812416283d8a6720",
}


def extract_table(path):
    text = subprocess.check_output(["pdftotext", "-layout", str(path), "-"]).decode()
    pattern = (
        r"(APO,\s*McD|Gem-N|GTC|McD)\s+(\d{3,5})\s+(\d+)\s+(\d{4}\.\d+)\s*\((\d+)\)"
    )
    result = [
        (site.replace(" ", ""), int(e), int(n), t, int(err))
        for site, e, n, t, err in re.findall(pattern, text)
    ]
    if len(result) != 15:
        raise ValueError("Expected 15 rows of Table 2")
    return result


def extract_plot(path):
    import pymupdf

    drawings = pymupdf.open(path)[112].get_drawings()

    def major(i, horizontal):
        for kind, p, q in drawings[i]["items"]:
            if (
                horizontal
                and abs(p.y - 446.22) < 0.05
                and abs(q.x - p.x) < 0.001
                and abs(q.y - p.y) > 5
            ):
                return p.x
            if not horizontal and abs(q.x - p.x) > 5:
                return p.y
        raise ValueError("Missing axis tick")

    x0 = major(135, True)
    x600 = major(141, True)
    y0 = major(18, False)
    y20 = major(13, False)
    result = []
    for i, site in ((94, "McD/APO"), (97, "GTC"), (101, "Gem-N"), (103, "MMT")):
        lines = drawings[i]["items"]
        take = len(lines) // 2
        for j in range(0, take, 2):
            _, center, top = lines[j]
            _, same, bottom = lines[j + take]
            if abs(center.x - same.x) > 0.01 or abs(center.y - same.y) > 0.01:
                raise ValueError("Mispaired error bar")
            d = (center.x - x0) * 600 / (x600 - x0)
            phase = (y0 - center.y) * 20 / (y20 - y0)
            # Retain the larger vertical half-span plus a 0.05 s vector-coordinate allowance.
            error = (
                max(abs(center.y - top.y), abs(center.y - bottom.y)) * 20 / (y20 - y0)
                + 0.05
            )
            result.append((site, round(d, 4), round(phase, 5), round(error, 5)))
    if len(result) != 23:
        raise ValueError("Expected 15 original and 8 later records")
    return sorted(result, key=lambda r: r[1])


def extract(folder, out):
    out.mkdir(parents=True, exist_ok=True)
    for name, digest in DIGEST.items():
        p = folder / ({"preprint": "hermes"}.get(name, name) + ".pdf")
        if hashlib.sha256(p.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Unknown {name} edition")
        if name == "thesis":
            header = (
                "facility",
                "plot_days",
                "O_minus_C_s",
                "stat_plus_digitization_s",
            )
            records = extract_plot(p)
        else:
            header = (
                "facility",
                "epoch",
                "eclipses",
                "BJD_TDB_minus_2450000",
                "uncertainty_last_digits",
            )
            records = extract_table(p)
        with (out / (name + ".csv")).open("w", newline="") as f:
            writer = csv.writer(f, lineterminator="\n")
            writer.writerow(header)
            writer.writerows(records)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdfs", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    extract(args.pdfs, args.out)
