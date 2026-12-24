"""Extract only filled Fig. 3b observation markers from the pinned authors' PDF."""

import argparse
import csv
import hashlib
import re
import subprocess
import tempfile
from pathlib import Path
from xml.etree import ElementTree

HERE = Path(__file__).resolve().parent
SHA256 = "9586796d70261054c34ea8419b435c4f7ed9d84c45fd2279871a6fe66b3c49df"
COLORS = {
    "rgb(50.19989%, 50.19989%, 50.19989%)": "all",
    "rgb(9.799194%, 50.999451%, 76.899719%)": "g",
    "rgb(100%, 34.899902%, 36.898804%)": "e",
}


def extract(pdf, out, curves):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != SHA256:
        raise ValueError("Expected the cited arXiv v2 PDF")
    with tempfile.TemporaryDirectory() as directory:
        svg = Path(directory) / "page.svg"
        subprocess.run(
            ["pdftocairo", "-f", "3", "-l", "3", "-svg", pdf, svg], check=True
        )
        paths = ElementTree.parse(svg).findall(".//{*}path")
    points = {}
    for path in paths:
        label = COLORS.get(path.get("fill"))
        d = path.get("d", "")
        if not label or d.count("C") != 8:
            continue
        coords = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?", d)]
        xs, ys = coords[::2], coords[1::2]
        x, y = (min(xs) + max(xs)) / 2, (min(ys) + max(ys)) / 2
        # Tick positions in the vector panel's device frame before group placement.
        if not (39.72 < x < 239.46 and 67.89 < y < 241.68):
            raise ValueError("Unexpected marker outside Fig. 3b")
        angle = round((x - 39.722224) * 6 / (239.459439 - 39.722224), 5)
        photons = (154.782649 - y) * 15 / (241.677929 - 154.782649)
        group = points.setdefault(angle, {})
        if label in group:
            raise ValueError("Duplicate marker")
        group[label] = f"{photons:.5f}"
    if len(points) != 32 or any(len(v) != 3 for v in points.values()):
        raise ValueError("Incomplete three-branch record")
    with out.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("angle_pi", "all", "g", "e"))
        for angle, values in sorted(points.items()):
            writer.writerow((f"{angle:.5f}", *(values[k] for k in ("all", "g", "e"))))

    # Secondary audit only: authors' drawn Eq. 6 solutions, stored separately.
    with curves.open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("branch", "angle_pi", "authors_curve_photons"))
        counts = []
        for path in paths:
            label = COLORS.get(path.get("stroke"))
            d = path.get("d", "")
            if not label or d.count("L") != 100:
                continue
            a, _, _, b, x0, y0 = map(float, path.get("transform")[7:-1].split(","))
            coords = [float(v) for v in re.findall(r"-?\d+(?:\.\d+)?(?:e[-+]?\d+)?", d)]
            counts.append(label)
            for x, y in zip(coords[::2], coords[1::2], strict=True):
                angle = (a * x + x0 - 39.722224) * 6 / (239.459439 - 39.722224)
                photons = (154.782649 - b * y - y0) * 15 / (241.677929 - 154.782649)
                writer.writerow((label, f"{angle:.6f}", f"{photons:.6f}"))
        if sorted(counts) != ["all", "e", "g"]:
            raise ValueError("Expected one drawn Eq. 6 curve per selection")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, default=HERE / "measurements.csv")
    p.add_argument("--curves", type=Path, default=HERE / "authors_curves.csv")
    args = p.parse_args()
    extract(args.pdf, args.out, args.curves)
