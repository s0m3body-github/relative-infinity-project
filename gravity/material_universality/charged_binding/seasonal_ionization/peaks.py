"""Fit the two resolved Doppler components independently in each Stark branch of Fig. 9."""

import argparse
from pathlib import Path

from ..rydberg_transport.extract import write
from .records import DATA, rows


def fit_peaks(out, spectra_path):
    import numpy as np
    from scipy.optimize import least_squares

    spectra = rows(spectra_path)
    peaks = []
    for setting in rows("stark_fields.csv"):
        nominal = float(setting["nominal_v_cm"])
        sweep = [r for r in spectra if float(r["nominal_v_cm"]) == nominal]
        x, y = np.array(
            [
                (float(r["relative_mhz"]), float(r["absorption_plot_units"]))
                for r in sweep
            ]
        ).T
        # Seeds and wide selection windows locate disjoint components only.
        # Centre, half splitting, widths, amplitudes and baseline all float.
        for k in (-2, 0, 2):
            seed = 77 * nominal * k / 2
            select = abs(x - seed) < 14
            freq, loss = x[select], y[select]

            def residual(p):
                ctr, half, left, right, w1, w2, base = p
                return (
                    base
                    + left * np.exp(-0.5 * ((freq - ctr + half) / w1) ** 2)
                    + right * np.exp(-0.5 * ((freq - ctr - half) / w2) ** 2)
                    - loss
                )

            p = least_squares(
                residual,
                [seed, 4.5, 0.32, 0.32, 1.7, 1.7, 0],
                bounds=(
                    [seed - 5, 2, 0, 0, 0.4, 0.4, -0.1],
                    [seed + 5, 8, 1, 1, 5, 5, 0.1],
                ),
            )
            if not p.success or any(p.active_mask):
                raise ValueError(f"Unresolved doublet at {nominal} V/cm, k={k}")
            ctr, half, *_ = p.x
            rms = np.sqrt(np.mean(p.fun**2))
            peaks.append(
                (
                    setting["nominal_v_cm"],
                    k,
                    len(freq),
                    f"{ctr:.6f}",
                    f"{half:.6f}",
                    f"{rms:.7f}",
                )
            )
    write(
        out / "stark_peaks.csv",
        [
            "nominal_v_cm",
            "k",
            "fit_points",
            "midpoint_mhz",
            "half_splitting_mhz",
            "rms_plot_units",
        ],
        peaks,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--spectra", type=Path, default=DATA / "stark_spectra.csv")
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    fit_peaks(args.out, args.spectra.resolve())
