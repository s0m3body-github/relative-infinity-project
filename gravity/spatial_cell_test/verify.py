"""Check agreement of exact and numerical diagnostics, and scan a second grid."""

import argparse
import csv
from pathlib import Path

import numpy as np

from gravity.vacuum_wave.mesh import Patch

from .cell import CellAdvance
from .certify_grid import HERE, save


def checks(out):
    with (out / "finite_grid.csv").open() as f:
        exact = list(csv.DictReader(f))
    with (out / "spectra.csv").open() as f:
        numerical = {
            (
                r["time_scale"],
                int(r["tilt"]),
                tuple(int(r[k]) for k in ("kx", "ky", "kz")),
            ): float(r["radius"])
            for r in csv.DictReader(f)
            if r["flat"] == "True"
        }
    for r in exact:
        grid = int(r["grid"])
        k = tuple(int(r[a]) for a in ("kx", "ky", "kz"))
        members = {tuple(x * u % grid for x in k) for u in range(1, grid, 2)}
        assert len(members) == int(r["multiplicity"])
        representatives = {min(v, tuple(-x % grid for x in v)) for v in members}
        radius = max(
            numerical[r["time_scale"], int(r["tilt"]), v] for v in representatives
        )
        assert (radius <= 1 + 1e-7) == (r["all_unit"] == "True")
        assert r["squarefree_minimal"] == "True"
    rows = []
    grid = 16
    for tilt in (1, -1):
        patch = Patch(tilt, time_scale=0.5)
        maximum = 0.0
        growing = 0
        total = 0
        for k in np.ndindex(grid, grid, grid):
            opposite = tuple(-x % grid for x in k)
            if k == (0, 0, 0) or k > opposite:
                continue
            q = CellAdvance(patch, 2 * np.pi * np.array(k) / grid).quotient
            radius = max(abs(np.linalg.eigvals(q)))
            maximum = max(maximum, radius)
            weight = 1 if k == opposite else 2
            growing += weight * int(radius > 1 + 1e-7)
            total += weight
        assert total == grid**3 - 1
        rows.append(
            {
                "grid": grid,
                "tilt": tilt,
                "time_scale": "1/2",
                "sectors": total,
                "growing": growing,
                "max_radius": maximum,
            }
        )
    save(out / "finer_grid_check.csv", rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    checks(p.parse_args().out)
