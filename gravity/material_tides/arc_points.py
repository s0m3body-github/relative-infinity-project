"""Read the visible April per-arc lunar Love numbers in Park et al., Extended Data Fig. 9b."""

import argparse
from datetime import date
from pathlib import Path
import numpy as np
import pymupdf
from .extract_tables import write_csv


def groups(values):
    return [
        v for v in np.split(values, np.flatnonzero(np.diff(values) > 1) + 1) if len(v)
    ]


def extract(pdf_path, out):
    with pymupdf.open(pdf_path) as doc:
        page = doc[19]
        if "Estimated k3 per arc" not in page.get_text():
            raise ValueError("Check the original figure numbering")
        pix = pymupdf.Pixmap(doc, page.get_images()[0][0])
        rgb = np.frombuffer(pix.samples, dtype=np.uint8).reshape(
            (pix.height, pix.width, pix.n)
        )
    if rgb.shape != (2414, 2114, 3):
        raise ValueError("The published raster has changed")
    r, g, b = rgb.astype(int).transpose(2, 0, 1)
    blue = (b - r > 70) & (g - r > 35) & (b > 112)
    grey = (r < 225) & (np.maximum(abs(r - g), abs(r - b)) < 3)
    # Interior printed gridlines of the enlarged lower panel.
    vertical = [
        i.mean()
        for i in groups(np.flatnonzero(grey[1365:2280].sum(0) > 600))
        if 300 < i.mean() < 2000
    ]
    horizontal = [
        i.mean()
        for i in groups(np.flatnonzero(grey[:, 220:2100].sum(1) > 1200))
        if 1450 < i.mean() < 2170 and not 1680 < i.mean() < 1710
    ]
    day_cal = np.polyfit(vertical, [-16, -9, 1, 8, 15, 22, 31, 38], 1)
    ordinate = np.polyfit(horizontal, [0.04, 0.02, 0, -0.02, -0.04], 1)
    scale = abs(ordinate[0])
    points = []
    for group in groups(np.flatnonzero(blue[1357:2275, :].sum(0) > 8)):
        x = round(group.mean())
        day_position = np.polyval(day_cal, x)
        day = int(round(day_position))
        if not 1 <= day <= 30:
            continue
        if abs(day_position - day) > 0.1:
            raise ValueError("Ambiguous plot date")
        widths = blue[1357:2290, x - 16 : x + 17].sum(1)
        features = groups(np.flatnonzero(widths >= 23) + 1357)
        marker = max(features, key=len)
        center = marker.mean()
        caps = [a.mean() for a in features if len(a) <= 5]
        kind = "two caps"
        if len(caps) == 2:
            half = (max(caps) - min(caps)) / 2
        elif len(caps) == 1:
            half = abs(center - caps[0])
            kind = "one cap, other end clipped"
        elif not caps:
            half = 16
            kind = "caps covered by marker, upper width"
        else:
            raise ValueError("Ambiguous arc error bar")
        points.append(
            (
                date(2012, 4, day).isoformat(),
                f"{np.polyval(ordinate,center):.7f}",
                f"{half*scale:.7f}",
                f"{2*scale:.7f}",
                kind,
            )
        )
    if len(points) != 13:
        raise ValueError("Missing or repeated visible April mark")
    out.mkdir(parents=True, exist_ok=True)
    write_csv(
        out / "grail_april.csv",
        ["date", "k3", "bar_half_width", "two_pixel_readout", "interval"],
        points,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--pdf", required=True, type=Path)
    p.add_argument("--out", required=True, type=Path)
    opt = p.parse_args()
    extract(opt.pdf, opt.out)
