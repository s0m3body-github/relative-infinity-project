"""Matched wave readouts and a directional stability check for two geometry choices."""

import argparse
from fractions import Fraction
from itertools import product
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "spatial-cell"
import matplotlib.pyplot as plt
import numpy as np

from gravity.vacuum_wave.evolution import initial_data
from gravity.vacuum_wave.mesh import CROSS, SPATIAL, Patch
from gravity.vacuum_wave.transport import ARMS, BASE, DURATION, benchmark, record

from .cell import BOUNDARY, VERTICES, CellAdvance, twice_weight
from .certify_grid import HERE, save


def incident(patch, n, mode, pol):
    # Spatial covector yielding the requested phase on each spatial lattice basis vector.
    w = np.linalg.solve(patch.input_basis[1:, 1:], mode)
    frequency = np.linalg.norm(w)
    direction = w / frequency
    x = np.array([1.0, 0.0, 0.0])
    x -= direction * (direction @ x)
    x /= np.linalg.norm(x)
    y = np.cross(direction, x)
    axes = np.stack((x, y, direction))
    gradient = np.r_[-frequency, w]
    edges = []
    for mask, top in [(m, 0) for m in SPATIAL + CROSS] + [(m, 1) for m in SPATIAL]:
        edge = patch.delta(mask)
        u, v, _ = axes @ edge[1:]
        length = u * u - v * v if pol == "plus" else 2 * u * v
        phase = 2 * np.pi / n * (gradient @ edge)
        origin = 2 * np.pi / n * (gradient @ patch.input_basis[0]) * top
        edges.append(
            length * np.exp(1j * (phase / 2 + origin)) * np.sinc(phase / (2 * np.pi))
        )
    return np.array(edges), frequency, axes


def loops():
    rows = []
    for scale in (Fraction(1), Fraction(1, 2)):
        for tilt in (1, -1):
            patch = Patch(tilt, time_scale=scale)
            for mode in ((0, 0, 1), (0, 1, 1), (1, -1, 1)):
                for n in (8, 16, 32, 64, 128, 256):
                    advance = CellAdvance(patch, 2 * np.pi * np.array(mode) / n)
                    for pol in ("plus", "cross"):
                        raw, freq, axes = incident(patch, n, mode, pol)
                        if mode == (0, 0, 1):
                            assert (
                                np.max(abs(initial_data(patch, n, pol) - raw)) < 1e-12
                            )
                        base = np.r_[BASE[0], BASE[1:] @ axes] / freq
                        duration = DURATION / freq
                        last = (
                            int(
                                np.ceil(
                                    (base[0] + duration) * n / patch.input_basis[0, 0]
                                )
                            )
                            + 1
                        )
                        strips, change, residual = advance.march(raw, last)
                        for j, original in enumerate(ARMS, 1):
                            arm = np.r_[0, original[1:] @ axes] / freq
                            observed, jump = record(
                                patch,
                                strips,
                                n,
                                arm,
                                base,
                                duration,
                                mode=mode,
                                screen_axes=axes[:2],
                            )
                            ref = benchmark(original, pol)
                            error = np.linalg.norm(observed - ref) / np.linalg.norm(ref)
                            rows.append(
                                {
                                    "tilt": tilt,
                                    "time_scale": str(scale),
                                    "mode": str(mode),
                                    "n": n,
                                    "pol": pol,
                                    "arm": j,
                                    "x_real": observed[0].real,
                                    "x_imag": observed[0].imag,
                                    "y_real": observed[1].real,
                                    "y_imag": observed[1].imag,
                                    "ref_x_real": ref[0].real,
                                    "ref_x_imag": ref[0].imag,
                                    "ref_y_real": ref[1].real,
                                    "ref_y_imag": ref[1].imag,
                                    "relative_error": error,
                                    "initial_projection": change,
                                    "residual": residual,
                                    "face_mismatch": jump,
                                }
                            )
    return rows


def scan():
    rows = []
    grid = 8
    for scale in (Fraction(1), Fraction(1, 2)):
        for tilt in (1, -1):
            patch = Patch(tilt, time_scale=scale)
            for k in product(range(grid), repeat=3):
                if k == (0, 0, 0) or k > tuple((-v) % grid for v in k):
                    continue
                angles = 2 * np.pi * np.array(k) / grid
                for flat in (False, True):
                    Q = CellAdvance(patch, angles, flat=flat).quotient
                    radius = max(abs(np.linalg.eigvals(Q)))
                    rows.append(
                        {
                            "tilt": tilt,
                            "time_scale": str(scale),
                            "flat": flat,
                            "kx": k[0],
                            "ky": k[1],
                            "kz": k[2],
                            "multiplicity": 1 if all(x in (0, 4) for x in k) else 2,
                            "radius": radius,
                        }
                    )
    return rows


def plot(out, waves, spectra):
    fig, (a, b) = plt.subplots(1, 2, figsize=(9, 3.7), layout="constrained")
    for tilt, colour in [(1, "#126c71"), (-1, "#a84e3b")]:
        for mode, line in [((0, 0, 1), "-"), ((0, 1, 1), "--"), ((1, -1, 1), ":")]:
            rr = [
                r
                for r in waves
                if r["time_scale"] == "1/2"
                and r["tilt"] == tilt
                and r["mode"] == str(mode)
            ]
            ns = sorted({r["n"] for r in rr})
            yy = [max(r["relative_error"] for r in rr if r["n"] == n) for n in ns]
            a.loglog(
                ns, yy, line, color=colour, marker=".", label=f"{mode}, tilt {tilt:+d}"
            )
    a.set(
        xlabel="Cells per logical period",
        ylabel="Largest relative loop error",
        title="Flat spatial cells, half step",
    )
    a.legend(fontsize=7, ncol=2, frameon=False)
    names = []
    values = []
    for flat in (False, True):
        for scale in ("1", "1/2"):
            names.append(("Flat cell" if flat else "Free diagonal") + "\nstep " + scale)
            values.append(
                [
                    sum(
                        r["multiplicity"]
                        for r in spectra
                        if r["flat"] == flat
                        and r["time_scale"] == scale
                        and r["tilt"] == tilt
                        and r["radius"] > 1 + 1e-7
                    )
                    for tilt in (1, -1)
                ]
            )
    xx = np.arange(len(names))
    for i, (tilt, col) in enumerate([(1, "#126c71"), (-1, "#a84e3b")]):
        b.bar(
            xx + (i - 0.5) * 0.34,
            np.array(values)[:, i],
            0.34,
            color=col,
            label=f"Tilt {tilt:+d}",
        )
    b.set(
        xticks=xx,
        xticklabels=names,
        ylabel="Growing sectors out of 511",
        title="Same periodic box and time steps",
    )
    b.tick_params(axis="x", labelsize=8)
    b.legend(fontsize=8, frameon=False)
    for ax in (a, b):
        ax.spines[["top", "right"]].set_visible(False)
    fig.savefig(out / "comparison.svg", metadata={"Date": None})
    plt.close(fig)


def draw_cell(out):
    xyz = VERTICES @ np.array([[1.0, 0.0], [0.46, 0.36], [0.0, 0.92]])
    fig, panels = plt.subplots(1, 2, figsize=(5.8, 2.1), layout="constrained")
    for ax, weight, title in zip(
        panels, (1, -1), ("Six face diagonals", "Six middle sides")
    ):
        for i, j in BOUNDARY:
            if (j - i).bit_count() == 1:
                ax.plot(*xyz[[i, j]].T, color="#b8c6c5", linewidth=1)
        for i, j in BOUNDARY:
            if twice_weight(i, j) == weight:
                ax.plot(*xyz[[i, j]].T, color="#126c71", linewidth=1.9)
        ax.plot(*xyz[[0, 7]].T, "--", color="#a84e3b", linewidth=1.7)
        ax.scatter(*xyz.T, color="#243a3e", s=11, zorder=4)
        for i, offset in ((0, (-5, -11)), (7, (0, 5))):
            ax.annotate(
                f"{i:03b}",
                xyz[i],
                xytext=offset,
                textcoords="offset points",
                fontsize=8,
            )
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=11)
        ax.margins(0.18)
        ax.axis("off")
    fig.savefig(out / "cell_geometry.svg", metadata={"Date": None})
    plt.close(fig)


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    waves = loops()
    spectra = scan()
    save(out / "loops.csv", waves)
    save(out / "spectra.csv", spectra)
    plot(out, waves, spectra)
    draw_cell(out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    run(p.parse_args().out)
