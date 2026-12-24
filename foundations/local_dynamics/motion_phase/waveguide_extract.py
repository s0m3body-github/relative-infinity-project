"""Recover only the measured Fig. 4 diamond centers from arXiv:physics/0503111v3."""

import argparse
import csv
import hashlib
from pathlib import Path
import re
import tarfile


def extract(archive, out):
    with tarfile.open(archive) as tar:
        drawing = tar.extractfile("A4c41fig4.ps").read()
    if (
        hashlib.sha256(drawing).hexdigest()
        != "2fb8850d706ed5f10c17784dc1eb444a44295e96b7b27dc79d4e186c93f6c038"
    ):
        raise ValueError("Use the Fig. 4 PostScript from the v3 source archive.")
    markers = re.findall(
        rb"^(\d+) (\d+) N M 13 13 - -13 13 - -13 -13 - 13 -13 - C", drawing, re.M
    )
    if len(markers) != 772:
        raise ValueError("Incomplete measurement markers.")
    out.parent.mkdir(parents=True, exist_ok=True)
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("x_center", "y_center"))
        writer.writerows((int(x), int(y) + 13) for x, y in markers)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument(
        "--out", type=Path, default=Path("build/rubidium-monitor/waveguide.csv")
    )
    args = parser.parse_args()
    extract(args.source, args.out)
