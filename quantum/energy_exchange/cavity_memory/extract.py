"""Read the open-circle population markers in Brune et al., Fig. 2 A-D."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
from PIL import Image, ImageDraw

HERE = Path(__file__).resolve().parent
DIGEST = "185f5914e29d1a6265cfe2acafa080834367ae21b7b4a5b4bffafbc6233b84b4"
# Ticks at 0, 30, 60, 90 us and transfer probabilities 0 and 0.5.
AXES = (
    (199.5, 753.5, 461, 238, 20, 501),
    (199, 752.5, 947, 702, 511, 990),
    (200, 753.5, 1437, 1192, 1002, 1479),
    (200, 753.5, 1926, 1681, 1491, 1970),
)


def read_markers(ink, image):
    # Later markers cover the right portion of some preceding open circles. Match them
    # right-to-left, ignoring pixels already covered by a successfully located circle.
    rows = []
    paint = ImageDraw.Draw(image)
    dy, dx = np.mgrid[-8:9, -8:9]
    radius2 = dx**2 + dy**2
    core = np.transpose(np.where(radius2 <= 3.8**2)) - 8
    ring = np.transpose(np.where((radius2 >= 5.9**2) & (radius2 <= 7.2**2))) - 8
    for panel, (left, right, bottom, half, top, end) in zip("ABCD", AXES):
        valid = np.ones_like(ink)
        for k in reversed(range(90)):
            # The figure has one marker per nominal 1 us channel.
            x0 = left + (k + 0.3) * (right - left) / 90
            ys = np.arange(top + 10, end - 10)
            trials = []
            for x in range(round(x0) - 2, round(x0) + 3):

                def matches(offsets, black):
                    j, i = offsets.T
                    yy = ys[:, None] + j
                    visible = valid[yy, x + i]
                    count = visible.sum(1)
                    score = ((ink[yy, x + i] == black) & visible).sum(1) / np.maximum(
                        count, 1
                    )
                    return score, count

                white, inner = matches(core, False)
                dark, outer = matches(ring, True)
                score = (white + dark) / 2
                score[(inner < 5) | (outer < 12) | (white < 0.77) | (dark < 0.77)] = 0
                trials.append((x, score))
            scores = np.stack([q for _, q in trials])
            i, j = np.unravel_index(scores.argmax(), scores.shape)
            best = scores[i, j]
            x, y = trials[i][0], ys[j]
            if best:
                # Average near-tied templates from the same ring, resolving flat maxima.
                near = (scores >= max(0.8, best - 0.025)) & (abs(ys - y) <= 3)
                ii, jj = np.where(near)
                if len(ii):
                    x = np.mean([trials[v][0] for v in ii])
                    y = np.mean(ys[jj])
            other = scores[:, abs(ys - y) > 6].max()
            accepted = bool(best >= 0.85 and best - other > 0.04)
            if accepted:
                ix, iy = round(x), round(y)
                patch = valid[iy - 8 : iy + 9, ix - 8 : ix + 9]
                patch[(dx + ix - x) ** 2 + (dy + iy - y) ** 2 <= 8**2] = False
                paint.ellipse(
                    (x - 3, y - 3, x + 3, y + 3), outline=(231, 45, 50), width=2
                )
            t = (x - left) * 90 / (right - left)
            p = (bottom - y) * 0.5 / (bottom - half)
            rows.append(
                dict(
                    panel=panel,
                    channel=k,
                    use=int(accepted),
                    x_pixel=round(float(x), 3) if accepted else "",
                    y_pixel=round(float(y), 3) if accepted else "",
                    effective_us=round(float(t), 5) if accepted else "",
                    transfer=round(float(p), 6) if accepted else "",
                    match_score=round(float(best), 3),
                    alternative_score=round(float(other), 3),
                )
            )
    return sorted(rows, key=lambda r: (r["panel"], r["channel"]))


def main(pdf, out):
    if sha256(pdf.read_bytes()).hexdigest() != DIGEST:
        raise ValueError("Expected the archived published Brune PDF")
    out.mkdir(exist_ok=True, parents=True)
    with TemporaryDirectory() as tmp:
        prefix = Path(tmp) / "figure"
        subprocess.run(
            ["pdfimages", "-png", "-f", "3", "-l", "3", pdf, prefix], check=True
        )
        with Image.open(str(prefix) + "-000.png") as original:
            image = original.convert("RGB")
            ink = np.asarray(original.convert("L")) < 128
    assert ink.shape == (2177, 2219)
    rows = read_markers(ink, image)
    with (out / "atomic_markers.csv").open("w") as f:
        w = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    image.crop((105, 10, 817, 1975)).save(out / "marker_audit.png")
    print({p: sum(r["use"] for r in rows if r["panel"] == p) for p in "ABCD"})


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/cavity-memory"))
    a = p.parse_args()
    main(a.pdf, a.out)
