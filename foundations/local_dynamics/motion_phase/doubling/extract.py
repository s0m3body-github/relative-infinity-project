"""Reproduce the published population and shot tables from their original archives."""

import argparse
import csv
from hashlib import sha256
from pathlib import Path

HASHES = {
    "kim": "dab1c8ecab502e38532589540984674327a9da0ce23130a9089f3776a48a8f0e",
    "li": "948d6b6e0286465d20bfc8fa47ef8f1a03fa8aa2c975e1ca72a251dbafacfe43",
    "schreiber": "d30683b20bad8c3234aa09d768f7e980762b469783f50636d234f60075bf0c45",
}


def kim(path, camera):
    import numpy as np
    from scipy.io import loadmat

    m = loadmat(path)
    a = m["fluodigreshape"]
    assert a.shape == (23, 2, 21, 26)
    before, after = a[:, 0], a[:, 1]
    assert np.array_equal(before.sum(-1), m["loading"])
    assert np.array_equal((before * after).sum(-1) / before.sum(-1), m["recapturerate"])
    assert np.array_equal(
        a.reshape(23, -1, order="F"), (m["fluoA"] >= m["thres"].T)[:, :1092]
    )
    if camera:
        from PIL import Image, ImageSequence

        with Image.open(camera) as im:
            assert im.n_frames == 1095
            for i, frame in enumerate(ImageSequence.Iterator(im)):
                arr = np.asarray(frame)
                # MATLAB stores one-based camera coordinates.
                vals = [
                    arr[y - 3 : y + 2, x - 3 : x + 2].mean()
                    for x, y in zip(
                        m["xx"].ravel().astype(int), m["yy"].ravel().astype(int)
                    )
                ]
                assert np.array_equal(vals, m["fluoA"][:, i]), i
    yield ("time_us", "repeat", "loaded_bits", "recaptured_bits")
    for j, t in enumerate(m["t"].ravel()):
        for rep in range(26):
            masks = [
                sum(int(v) << s for s, v in enumerate(a[:, k, j, rep])) for k in (0, 1)
            ]
            yield (repr(float(t)), rep, *masks)


def li(path):
    from openpyxl import load_workbook

    yield ("setting", "site", "time_us", "excited", "error_low", "error_high")
    book = load_workbook(path, read_only=True, data_only=True)
    for driven in (5, 6):
        for row in list(book[f"Addressing atom {driven}"].values)[1:]:
            assert row[0] == row[4]
            for site, i in ((5, 0), (6, 4)):
                yield (
                    f"drive{driven}",
                    site,
                    row[i],
                    round(1 - row[i + 1], 6),
                    row[i + 2],
                    row[i + 2],
                )


def schreiber(path):
    import pymupdf

    # Figure, PDF page, site rows/columns, x tick interval in µs, acquisition step in µs.
    settings = [
        ("5.2", 82, 5, 12.5, 0.5),
        ("5.3", 83, 5, 25, 1.5),
        ("5.5", 86, 3, 1, 0.1),
        ("5.6", 87, 3, 50, 2),
    ]
    yield ("setting", "site", "time_us", "excited", "error_low", "error_high")
    with pymupdf.open(path) as doc:
        for name, pg, n, tick, step in settings:
            ds = doc[pg - 1].get_drawings()
            grids = [
                d["rect"]
                for d in ds
                if d["color"] and abs(d["color"][0] - 0.45093) < 1e-4
            ]
            blue = [d for d in ds if d["color"] and abs(d["color"][0] - 0.12158) < 1e-4]
            dots = [
                d["rect"] for d in blue if d["type"] == "fs" and len(d["items"]) == 8
            ]
            bars = [
                d["rect"] for d in blue if d["type"] == "s" and len(d["items"]) == 1
            ]
            assert len(dots) == len(bars)
            stride = len(grids) // (n * n)
            for s in range(n * n):
                panel = grids[s * stride : (s + 1) * stride]
                gx = sorted(r.x0 for r in panel if r.width == 0)
                gy = sorted(r.y0 for r in panel if r.height == 0)
                assert len(gx) == 3 and len(gy) in (3, 6)
                height = gy[-1] - gy[0]
                group = len(dots) // (n * n)
                row, col = divmod(s, n)
                site = f"{(7 if n==5 else 8)+row},{(6 if n==5 else 7)+col}"
                for j in range(
                    group - (1 if n == 3 else 0)
                ):  # Nine-panel figures repeat the marker in each legend.
                    r = dots[s * group + j]
                    b = bars[s * group + j]
                    x, y = (r.x0 + r.x1) / 2, (r.y0 + r.y1) / 2
                    assert abs(b.x0 - x) < 0.002 and b.y0 - 0.002 <= y <= b.y1 + 0.002
                    t = tick * (x - gx[0]) / (gx[1] - gx[0])
                    idx = round(t / step)
                    assert idx == j and abs(t / step - idx) < 0.03
                    yield (
                        name,
                        site,
                        round(step * idx, 5),
                        round((gy[-1] - y) / height, 6),
                        round(max(0, b.y1 - y) / height, 6),
                        round(max(0, y - b.y0) / height, 6),
                    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", choices=HASHES)
    p.add_argument("path", type=Path)
    p.add_argument("--camera", type=Path)
    p.add_argument("--out", type=Path, required=True)
    a = p.parse_args()
    if sha256(a.path.read_bytes()).hexdigest() != HASHES[a.source]:
        raise ValueError("Source file does not match the published version used here")
    fn = {"kim": kim, "li": li, "schreiber": schreiber}[a.source]
    data = fn(a.path, a.camera) if a.source == "kim" else fn(a.path)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open("w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows(data)
