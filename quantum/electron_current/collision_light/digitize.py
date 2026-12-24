"""Reproduce the two published figure extractions from local publisher PDFs (requires PyMuPDF)."""

import argparse
import csv
from pathlib import Path


# Coordinates in the embedded 709 x 968 pixel figure, read at the printed markers and caps.
# Each entry gives the nominal angle, observed centre, top, bottom and PECS curve y at nominal angle.
# The large-angle apparatus correction was applied by the experimenters.
ERRATUM = [
    (10, (284, 266, 302, 300), (510, 483, 536, 477.5)),
    (15, (344, 331, 357, 332), (556, 532, 580, 522)),
    (20, (329.5, 320, 339, 330), (582, 559, 605, 549.5)),
    (30, (201, 185, 217, 235), (609, 588, 629, 573)),
    (40, (97.5, 75, 120, 99), (666, 648, 683, 610.5)),
    (60, (56, 31, 81, 46), (704.5, 678, 730, 721.5)),
    (70, (98, 82, 113, 78.5), (757.5, 737, 778, 749)),
    (80, (135, 115, 155, 114.5), (762, 735, 789, 744)),
    (90, (150, 129, 171, 141.5), (745, 716, 774, 714.5)),
    (100, (186.5, 173, 200, 153), (681, 648, 713, 674.5)),
    (120, (157.5, 141, 174, 135), (685.5, 655, 716, 615.5)),
    (140, (111.5, 94, 129, 88.5), (663, 629, 697, 613)),
]


def erratum(document, destination):
    page = document[-1]
    (figure,) = page.get_images()
    if tuple(figure[2:4]) != (709, 968):
        raise ValueError("Check the original image calibration for this PDF edition")
    with (destination / "correlations_2006.csv").open("w", newline="") as fp:
        out = csv.writer(fp)
        out.writerow(("angle", "parameter", "value", "quoted", "pecs", "reduction"))
        for angle, lam, real in ERRATUM:
            for name, (center, top, bottom, theory), zero, scale in (
                ("lam", lam, 418.2, 392.9),
                ("real", real, 783.6, 966.7),
            ):
                out.writerow(
                    (
                        angle,
                        name,
                        round((zero - center) / scale, 4),
                        round((bottom - top) / (2 * scale), 4),
                        round((zero - theory) / scale, 4),
                        "reanalysed" if angle >= 80 else "original in figure",
                    )
                )


def interpolate(lines, x):
    for kind, a, b in lines:
        if kind != "l":
            raise ValueError("Expected vector line segments")
        if a.x <= x <= b.x:
            return a.y + (b.y - a.y) * (x - a.x) / (b.x - a.x)
    raise ValueError("Angle falls outside the plotted curve")


def ccc(document, destination):
    # First grid and thick curve for Fig. 5, followed by Figs. 6 and 7.
    axes = [
        (8, 22, 180.079, 401.606, 189.244, 59.019),
        (9, 22, 177.048, 401.695, 173.374, 73.442),
        (9, 39, 176.488, 401.68, 388.050, 73.621),
    ]
    angular = (4, 6, 8, 10, 15, 20, 25, 30, 40)
    columns = []
    for page, number, left, right, zero, scale in axes:
        (path,) = (d for d in document[page].get_drawings() if d["seqno"] == number)
        columns.append(
            [
                round(
                    (zero - interpolate(path["items"], left + (right - left) * a / 180))
                    / scale,
                    4,
                )
                for a in angular
            ]
        )
    with (destination / "ccc_2004.csv").open("w", newline="") as fp:
        writer = csv.writer(fp)
        writer.writerow(("angle", "p1", "p2", "p3"))
        writer.writerows(zip(angular, *columns))


if __name__ == "__main__":
    import pymupdf

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stokes", type=Path)
    parser.add_argument("corrigendum", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    arg = parser.parse_args()
    arg.out.mkdir(parents=True, exist_ok=True)
    with pymupdf.open(arg.stokes) as doc:
        ccc(doc, arg.out)
    with pymupdf.open(arg.corrigendum) as doc:
        erratum(doc, arg.out)
