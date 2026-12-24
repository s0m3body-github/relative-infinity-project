"""Reproduce the frequency enclosures, refinement comparison and mirror-drive check."""

import csv
import sys
from math import hypot, pi

from simulator import standard

from . import bridge


def mode_vector(level, cells, box):
    """One inverse iteration at the enclosed eigenvalue. Check its residual explicitly."""
    lo, hi = bridge.level_bounds(level, cells, box)
    shift = float((lo + hi) / 2)
    n = cells * box - 1
    t = cells**2
    pivots, rhs = [], []
    for j in range(1, n + 1):
        d = 2 * t + j / cells - shift
        pivots.append(d - t**2 / pivots[-1] if pivots else d)
        rhs.append(1 + t * rhs[-1] / pivots[-2] if rhs else 1)
    vector = [0.0] * (n + 2)
    for j in range(n, 0, -1):
        vector[j] = (rhs[j - 1] + t * vector[j + 1]) / pivots[j - 1]
    length = hypot(*vector)
    v = [x / length for x in vector]
    residual = hypot(
        *(
            (2 * t + j / cells - shift) * v[j] - t * (v[j - 1] + v[j + 1])
            for j in range(1, n + 1)
        )
    )
    if residual > 1e-6:
        raise ArithmeticError("Unresolved finite-grid eigenvector")
    return v


def pi_speeds(cells=64, box=20):
    """First full-transfer mirror velocities for rays at the acceptance endpoints."""
    i, j = 1, 3
    vi, vj = (mode_vector(n, cells, box) for n in (i, j))
    # Sums over orthonormal site amplitudes use dimensionless x = z/length.
    xij = abs(
        sum(k / cells * a * b for k, (a, b) in enumerate(zip(vi, vj, strict=True)))
    )
    h, m, g = map(float, (bridge.H, bridge.NEUTRON_KG, bridge.PF2_G))
    hbar = h / (2 * pi)
    length = (hbar**2 / (2 * m**2 * g)) ** (1 / 3)
    f = float(sum(bridge.frequency_bounds(i, j, cells_per_length=cells, box=box)) / 2)
    omega_per_speed = m * (2 * pi * f) * length * xij / hbar
    # A 0.20 m driven region, horizontal speed endpoints in m/s, result in mm/s.
    return tuple(1000 * pi * v / (0.20 * omega_per_speed) for v in (5.6, 9.5))


def main():
    output = csv.writer(sys.stdout, lineterminator="\n")
    output.writerow(
        [
            "lower",
            "upper",
            "cells_per_length",
            "box",
            "finite_Hz",
            "bracket_width_Hz",
            "continuum_Hz",
            "finite_minus_continuum_Hz",
        ]
    )
    for i, j in ((1, 3), (1, 4), (2, 4), (2, 5), (1, 6)):
        g = bridge.CORNER_CUBE_G if j == 6 else bridge.PF2_G
        ref = standard.neutron_transition_hz(i, j, g, bridge.NEUTRON_KG, bridge.H)
        grids = (
            ((32, 20), (64, 20), (128, 20), (128, 24))
            if j == 6
            else ((16, 20), (32, 20), (64, 20), (64, 24))
        )
        for s, box in grids:
            lo, hi = bridge.frequency_bounds(i, j, g, cells_per_length=s, box=box)
            mid = float((lo + hi) / 2)
            output.writerow(
                [
                    i,
                    j,
                    s,
                    box,
                    f"{mid:.8f}",
                    f"{float(hi - lo):.9f}",
                    f"{ref:.8f}",
                    f"{mid - ref:+.8f}",
                ]
            )
    for s in (32, 64):
        low, high = pi_speeds(s)
        print(
            f"Cells/length {s}, first-transfer velocity range {low:.4f}–{high:.4f} mm/s",
            file=sys.stderr,
        )


if __name__ == "__main__":
    main()
