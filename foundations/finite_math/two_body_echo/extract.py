"""Recover Westphal et al.'s points and fit intervals from the two original figure assets."""

import argparse
import csv
import hashlib
from pathlib import Path
import tarfile

DATA = Path(__file__).with_name("data")
ASSETS = {
    "images/bonfire_hot.png": "685c847361cf03c7a18bac2bff9f4ffa1d0596978055d60a0addf931ea35e1f7",
    "gravity.pdf": "506e23ce29006b37a37d21e04e2a6bde9713b5da322ab13ad79fb062b50a4c8f",
}


def force_rows(png):
    import numpy as np
    import pymupdf

    pix = pymupdf.Pixmap(png)
    rgb = np.frombuffer(pix.samples, dtype=np.uint8).reshape(
        (pix.height, pix.width, pix.n)
    )
    # The published PNG is transparent. Composite premultiplied channels on white.
    channels = rgb[:, :, :3].astype(int)
    if pix.alpha:
        channels += 255 - rgb[:, :, 3:].astype(int)
    r, g, b = channels.transpose(2, 0, 1)
    markers = (
        (r >= 20) & (g > 0.23 * r) & (g < 0.3 * r) & (b > 0.045 * r) & (b < 0.098 * r)
    )
    red_band = (r - g > 12) & (r - b > 20)
    rows = []
    for i in range(64):
        distance = (265 + 5 * i) / 100
        x = round(462 + (distance - 3) * (1883 - 462) / 2.5)
        ys = np.where(markers[809:1336, x - 6 : x + 7])[0] + 809
        if x > 1590:
            ys = ys[ys > 1150]  # remove the legend
        ymin, ymax = int(min(ys)), int(max(ys))
        if ymax - ymin > 12:
            raise ValueError(f"Failed to isolate the marker at {distance} mm")
        yc = (ymin + ymax) / 2
        # All observed marker pixels fit inside a disk of radius 7. Pad one axis pixel.
        rows.append(
            dict(
                distance_mm=f"{distance:.2f}",
                force_fn=f"{(1120-yc)/9:.6f}",
                centre_allowance_fn=f"{(8-(ymax-ymin)/2)/9:.6f}",
                x=x,
                centre_y=yc,
                right_band_visible_width_fn="",
            )
        )
    for a, b in zip(rows, rows[1:]):
        x = round((a["x"] + b["x"]) / 2)
        y = round((a["centre_y"] + b["centre_y"]) / 2)
        marks = np.where(red_band[y - 10 : y + 11, x])[0]
        if marks.size:
            # Report only the span of visible colored pixels. Black overprint can hide part of the band.
            a["right_band_visible_width_fn"] = (
                f"{(int(max(marks))-int(min(marks))+1)/9:.6f}"
            )
    return rows


def trace_rows(pdf):
    import pymupdf

    with pymupdf.open(stream=pdf, filetype="pdf") as doc:
        paths = doc[0].get_drawings()
    y6, y8 = [paths[i]["rect"].y0 for i in (69, 70)]
    factor = 2 / (y6 - y8)
    runs, rows = {}, []
    for rect, line in zip(paths[9:38], paths[72:101], strict=True):
        box, mark = rect["rect"], line["rect"]
        if (
            rect["fill"] != line["color"]
            or abs(mark.y0 - (box.y0 + box.y1) / 2) > 0.001
            or abs(box.x0 - mark.x0) > 0.001
        ):
            raise ValueError(
                "Figure 4 rectangle does not match its independently drawn centre"
            )
        color = rect["fill"]
        if color not in runs:
            runs[color] = len(runs) + 1
        run = runs[color]
        rows.append(
            dict(
                run=run,
                segment=1 + sum(v["run"] == run for v in rows),
                g_1e11=f"{6+(y6-mark.y0)*factor:.7f}",
                se_1e11=f"{box.height*factor/2:.7f}",
                figure3=int(box == paths[38]["rect"]),
            )
        )
    return rows


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    args = p.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    with tarfile.open(args.archive) as archive:
        for (name, digest), extract, filename in zip(
            ASSETS.items(),
            (force_rows, trace_rows),
            ("gold_force.csv", "gold_traces.csv"),
            strict=True,
        ):
            data = archive.extractfile(name).read()
            if hashlib.sha256(data).hexdigest() != digest:
                raise ValueError(f"Unexpected source figure version for {name}")
            rows = extract(data)
            with (args.out / filename).open("w", newline="") as f:
                writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
                writer.writeheader()
                writer.writerows(rows)


if __name__ == "__main__":
    main()
