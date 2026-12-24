"""Independently locate each published vertical bar near the archived Fig. 2/5 landmarks."""

import argparse
import hashlib
from itertools import groupby
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from PIL import Image
import numpy as np

from .study import HERE, table

DIGEST = "e3365f01f784a9b01181c62d00ae7b4600853b73d931c5faa1af4cfcab7225d7"


def check(pdf):
    if hashlib.sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Input is not the calibrated primary scan")
    bars = table(HERE / "data/grangier_bars.csv")
    with TemporaryDirectory() as tmp:
        for figure, page, origin in (("2", 4, (515, 1875)), ("5", 6, (655, 2025))):
            prefix = Path(tmp) / f"fig{figure}"
            subprocess.run(
                [
                    "pdfimages",
                    "-png",
                    "-f",
                    str(page),
                    "-l",
                    str(page),
                    str(pdf),
                    str(prefix),
                ],
                check=True,
            )
            with Image.open(str(prefix) + "-000.png") as im:
                ink = np.asarray(im.convert("L")) < 128
            for row in (r for r in bars if r["figure"] == figure):
                x, hi, lo = (int(row[k]) for k in ("x_px", "top_px", "bottom_px"))
                # A dark vertical stroke is a separate measurement of the printed bar.
                x0, y0 = origin
                runs = []
                for col in range(x - 4, x + 5):
                    ys = (
                        np.flatnonzero(ink[y0 + hi - 9 : y0 + lo + 10, x0 + col])
                        + hi
                        - 9
                    )
                    for _, group in groupby(enumerate(ys), key=lambda v: v[1] - v[0]):
                        seg = [v for _, v in group]
                        runs.append((seg[0], seg[-1]))
                first, last = max(runs, key=lambda span: span[1] - span[0])
                if max(abs(first - hi), abs(last - lo)) > 6:
                    raise ValueError(f"Unconfirmed bar {figure}, {x}, {first}, {last}")
    print(f"Verified {len(bars)} printed bars against the original scan.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    check(p.parse_args().pdf)
