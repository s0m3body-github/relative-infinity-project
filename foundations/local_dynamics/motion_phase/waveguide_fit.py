"""Find fringe frequency in disjoint ranges of independently metered incident power."""

import argparse
import csv
from pathlib import Path

import numpy as np

from .coupling import DATA
from .polarization.reconstruct import trace_fit
from .waveguide import slope


def design(x, frequency):
    angle = 2 * np.pi * frequency * x
    return np.column_stack((np.ones_like(x), np.cos(angle), np.sin(angle)))


def fit(x, y):
    frequency = trace_fit(x, y, np.ones(len(y)))
    coeff = np.linalg.lstsq(design(x, frequency), y, rcond=None)[0]
    return frequency, coeff


def analyze(out, plot):
    out.mkdir(parents=True, exist_ok=True)
    pts = np.genfromtxt(DATA / "waveguide.csv", delimiter=",", names=True)
    # Outer tick centers. Intermediate ticks agree to within one drawing unit.
    x = (pts["x_center"] - 746) * 1.5 / (4755 - 746)
    y = (3760 - pts["y_center"]) * 0.5 / (3760 - 701)
    early, late = x <= 0.5, x > 1
    full_f, _ = fit(x, y)
    early_f, early_coeff = fit(x[early], y[early])
    late_f, _ = fit(x[late], y[late])
    print(
        f"early ({sum(early)}) {early_f:.8f}, late ({sum(late)}) {late_f:.8f}, "
        f"full ({len(y)}) {full_f:.8f} cycles/√mW"
    )
    for label, mask in (("low", early), ("high", late)):
        blocks = np.array_split(np.flatnonzero(mask), 4)
        slopes = []
        for block in blocks:
            keep = mask.copy()
            keep[block] = False
            slopes.append(fit(x[keep], y[keep])[0])
        print(
            f"{label} leave-one-contiguous-quarter-out range: {min(slopes):.6f}..{max(slopes):.6f}"
        )
    print(f"TE10 nominal {slope():.8f}, full ratio {full_f/slope():.8f}")
    print(
        f"Nominal transit required to recover authors' ratio: {14*full_f/slope()/0.987:.4f} ms"
    )
    # Read phase in disjoint bins while allowing visibility and background to vary.
    # Fix the reference slope and phase on low power. No unwrap across bins is imposed.
    phi = np.arctan2(early_coeff[2], early_coeff[1])
    results = []
    for i in range(9):
        left, right = 1 + i / 10, 1 + (i + 1) / 10
        sel = (x > left) & (x <= right)
        co = np.linalg.lstsq(design(x[sel], early_f), y[sel], rcond=None)[0]
        lag = np.angle(np.exp(1j * (np.arctan2(co[2], co[1]) - phi))) / (2 * np.pi)
        results.append((left, right, int(sum(sel)), lag, np.hypot(*co[1:])))
    print(
        "Observed minus forecast peak phase (cycles, modulo 1):",
        ", ".join(f"{r[3]:+.4f}" for r in results),
    )
    with (out / "waveguide_phase.csv").open("w", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(
            (
                "sqrt_mW_low",
                "sqrt_mW_high",
                "points",
                "peak_lag_cycles",
                "contrast_amplitude",
            )
        )
        writer.writerows(results)
    with (out / "waveguide_slopes.csv").open("w", newline="") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(("range", "points", "cycles_per_sqrt_mW"))
        writer.writerows(
            (name, n, format(rate, ".10f"))
            for name, n, rate in (
                ("low", sum(early), early_f),
                ("high", sum(late), late_f),
                ("all", len(y), full_f),
            )
        )
    if plot:
        import matplotlib.pyplot as plt

        fig, (ax, bx) = plt.subplots(
            2, 1, figsize=(8, 5), layout="constrained", height_ratios=[2, 1]
        )
        ax.plot(x, y, ".", ms=2.5, color="#294b62")
        ax.axvspan(0, 0.5, alpha=0.12, color="#158567", label="Frequency calibration")
        ax.axvspan(1, 1.9, alpha=0.09, color="#b85825", label="Held-out power")
        ax.set(
            ylabel="Normalized fluorescence",
            xlim=(0, 1.9),
            xlabel="Square root of metered incident power (√mW)",
        )
        ax.legend(loc="upper right", ncol=2)
        bx.axhline(0, color="0.4", lw=1)
        bx.plot(
            [(r[0] + r[1]) / 2 for r in results],
            [r[3] for r in results],
            "o-",
            color="#a24625",
        )
        bx.set(
            ylabel="Peak lag (cycles)",
            xlabel="Square root of metered incident power (√mW)",
        )
        fig.savefig(out / "waveguide_phase.png", dpi=170)
        plt.close(fig)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/rubidium-monitor"))
    parser.add_argument("--figure", action="store_true")
    args = parser.parse_args()
    analyze(args.out, args.figure)
