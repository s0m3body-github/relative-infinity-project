"""Recover the filled 39%, 86%, 98% contours of Singha et al., Figure 4."""

from pathlib import Path
from functools import lru_cache
import hashlib, json, re, subprocess
import xml.etree.ElementTree as ET
import numpy as np

HERE = Path(__file__).parent
OUTPUT = HERE / "j1757.json"
SOURCE = HERE.parents[2] / "build/double-action/j.pdf"
SHA = "31f64bba054d88d0f52ce98d5e71d79d1512195db84bfb80c74d628d92661c34"
X0, Y0 = 216.438747, 271.53862
DX, DY = 113.091111 / 4, 99.805 / 5


def extract():
    if hashlib.sha256(SOURCE.read_bytes()).hexdigest() != SHA:
        raise ValueError("source changed")
    page = subprocess.check_output(
        ["pdftocairo", "-svg", "-f", "7", "-l", "7", str(SOURCE), "-"]
    )
    paths = [v for v in ET.fromstring(page).iter() if v.tag.endswith("path")]

    def points(s):
        return np.array(
            [list(map(float, p)) for p in re.findall(r"([0-9.]+) ([0-9.]+)", s)]
        )

    lines = [x for x in paths if "stroke" in x.attrib]
    ticks = np.array([points(x.get("d"))[0] for x in lines[82:90]])
    np.testing.assert_allclose(ticks[:4, 0], X0 + 4 * DX * np.arange(4), atol=0.02)
    np.testing.assert_allclose(ticks[4:, 1], Y0 + 5 * DY * np.arange(-1, 3), atol=0.02)
    curves = []
    for color in ("rgb(7.450867%", "rgb(11.372375%", "rgb(16.470337%"):
        (path,) = [
            x
            for x in paths
            if x.get("fill", "").startswith(color) and len(x.get("d")) > 2000
        ]
        xy = points(path.get("d").split(" Z M ")[0])
        x, y = (xy.T - np.array([[320.398917], [253.041012]])) / np.array(
            [[0.244203], [-0.244203]]
        )
        curves.append(np.stack([x, y], axis=-1).tolist())
    if list(map(len, curves)) != [92, 189, 305]:
        raise ValueError("different filled contours")
    return dict(paper=SHA, levels=[39, 86, 98], curves=curves)


@lru_cache(maxsize=3)
def read(level):
    data = json.loads(OUTPUT.read_bytes())
    if data["paper"] != SHA:
        raise ValueError("source digest")
    return np.array(data["curves"][level])


def classify(theta, gamma, level=2, pad=1.5):
    """Sign of inclusion, zero within the plotting tolerance of a segment."""
    xy = read(level)
    x = X0 + theta * DX
    y = Y0 + (gamma - 3590) * DY
    inside = np.zeros_like(x, dtype=bool)
    near = np.zeros_like(x, dtype=bool)
    for (a, b), (c, d) in zip(xy, np.roll(xy, -1, axis=0)):
        if d != b:
            inside ^= (
                (y >= min(b, d))
                & (y < max(b, d))
                & (x < a + (y - b) * (c - a) / (d - b))
            )
        if a == c and b == d:
            continue
        ix = (
            (y >= min(b, d) - pad)
            & (y <= max(b, d) + pad)
            & (x >= min(a, c) - pad)
            & (x <= max(a, c) + pad)
        )
        if ix.any():
            u, v = x[ix] - a, y[ix] - b
            w = np.clip(
                (u * (c - a) + v * (d - b)) / ((c - a) ** 2 + (d - b) ** 2), 0, 1
            )
            near[ix] |= (u - w * (c - a)) ** 2 + (v - w * (d - b)) ** 2 <= pad**2
    return np.where(near, 0, np.where(inside, 1, -1))


if __name__ == "__main__":
    OUTPUT.write_text(json.dumps(extract(), separators=(",", ":")) + "\n")
    for j in range(3):
        print(
            j,
            classify(
                np.array([5.0, -4.0, 12.0, 0.0]),
                np.array([3592.5, 3593.0, 3592.5, 3586.0]),
                j,
            ),
        )
