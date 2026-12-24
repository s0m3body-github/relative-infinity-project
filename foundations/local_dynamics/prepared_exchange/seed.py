"""Recover visible seed coherences using the printed zero plane and vertical scale."""

import argparse
from pathlib import Path
import numpy as np
from scipy.ndimage import label, find_objects
from quantum.energy_exchange.shared_phase.energy import page_image, GROUP
from foundations.local_dynamics.phase_carrier.study import save


def centers(mask, minimum):
    ids, _ = label(mask)
    points = []
    for k, box in enumerate(find_objects(ids), 1):
        yy, xx = np.nonzero(ids[box] == k)
        if len(xx) >= minimum:
            points.append([xx.mean() + box[1].start, yy.mean() + box[0].start])
    return np.array(points)


def homography(grid, points):
    rows = []
    for (i, j), (x, y) in zip(grid, points, strict=True):
        rows.extend(
            [[1, i, j, 0, 0, 0, -x * i, -x * j], [0, 0, 0, 1, i, j, -y * i, -y * j]]
        )
    a = np.linalg.lstsq(rows, points.ravel(), rcond=None)[0]
    return np.array([a[:3], a[3:6], [1, *a[6:]]])


def project(h, ij):
    coords = np.c_[np.ones(len(ij)), ij] @ h.T
    return coords[:, :2] / coords[:, 2, None]


def extract(pdf, out):
    raster = page_image(pdf, 13, GROUP)
    rows = []
    for tag, ox in (("W", 0), ("W-like", 313)):
        a = raster[:184, ox : ox + 310]
        r, g, b = a.transpose(2, 0, 1)
        floors = centers(
            (abs(r - b) < 6) & (abs(r - g) < 6) & (g >= 145) & (g <= 160), 140
        )
        tops = centers((g - r > 30) & (g - b > 1) & (g > 102) & (g < 132), 150)
        grid = np.array(
            [
                (i, j)
                for i in range(8)
                for j in range(8)
                if not (i in (1, 2, 4) and j in (1, 2, 4))
            ]
        )
        h = np.array([[72, 16, 20], [99, 10, -8.5], [1, 0, 0]])
        for radius in (6, 3, 1.8):
            dist = np.linalg.norm(
                project(h, grid)[:, None, :] - floors[None, :, :], axis=2
            )
            valid = dist.min(axis=1) < radius
            xy = floors[dist.argmin(axis=1)[valid]]
            h = homography(grid[valid], xy)
        floor_error = np.max(np.linalg.norm(project(h, grid[valid]) - xy, axis=1))
        # The axis ticks lie one matrix step outside the drawn plane. Infer its
        # grid position from the zero tick. Weak perspective changes with height.
        ticks = np.array([25, 61, 98, 135, 173]) - (tag == "W-like") * 0.5
        xaxis = 53
        anchor = np.linalg.solve(h, [xaxis, ticks[2], 1])
        base = h @ (anchor / anchor[0])
        z = np.array([0.5, 0.25, -0.25, -0.5])
        y = ticks[[0, 1, 3, 4]]
        bz, dz = np.linalg.lstsq(np.c_[z, -z * y], y * base[2] - base[1], rcond=None)[0]

        def height(i, j, top_y):
            q = h @ np.array([1, i, j])
            return (top_y * q[2] - q[1]) / (bz - top_y * dz)

        def add_entry(i, j, coord, corner=False):
            ix, jx = (i + 0.45, j - 0.45) if corner else (i, j)
            floor = project(h, [(ix, jx)])[0]
            rows.append(
                dict(
                    seed=tag,
                    row=i,
                    col=j,
                    feature="exposed lower corner" if corner else "top center",
                    pixel_x=coord[0] + ox,
                    pixel_y=coord[1],
                    floor_y=floor[1],
                    real=height(ix, jx, coord[1]),
                    max_floor_residual_px=floor_error,
                )
            )

        used = set()
        for i in (1, 2, 4):
            for j in (1, 2, 4):
                if tag == "W-like" and (i == 2) != (j == 2):
                    continue
                # Correspondence by horizontal position; bars displaced vertically.
                floor_x = project(h, [(i, j)])[0, 0]
                k = int(np.argmin(abs(tops[:, 0] - floor_x)))
                assert k not in used and abs(tops[k, 0] - floor_x) < 5
                used.add(k)
                add_entry(i, j, tops[k])
        if tag == "W-like":
            # One brown pillar extends beyond the foreground tiles. The
            # other partly covered negative pillars are not independent readings.
            yy, xx = np.nonzero(
                (r > g + 13)
                & (g > b + 15)
                & (np.indices(r.shape)[0] >= 145)
                & (np.indices(r.shape)[1] >= 116)
                & (np.indices(r.shape)[1] <= 134)
            )
            m = yy >= yy.max() - 1
            add_entry(2, 1, (xx[m].mean(), yy[m].mean()), True)
    out.mkdir(exist_ok=True, parents=True)
    save(out / "seed_readings.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("pdf", type=Path)
    p.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    a = p.parse_args()
    extract(a.pdf, a.out)
