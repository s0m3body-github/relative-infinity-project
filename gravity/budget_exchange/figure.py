"""Plot model response and the range of its certified stationary accuracy."""

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["svg.hashsalt"] = "budget-exchange"
import matplotlib.pyplot as plt
import numpy as np
from flint import fmpq as Q
from flint import fmpq_poly as Poly

from .field import HERE, bounds


def evaluate(p, x):
    return np.polynomial.polynomial.polyval(x, [float(v) for v in p.coeffs()])


def draw(out):
    fig, (left, right) = plt.subplots(1, 2, figsize=(9.5, 3.55), layout="constrained")
    speed = np.linspace(0, 0.8, 161)
    f = np.sqrt(1 - speed**2)
    for y, label, color in (
        (f, "Clock rate", "#126769"),
        ((1 + speed**2) / f, "Source per rest energy", "#a04430"),
        (f**3, "Added source at fixed momentum", "#4b5687"),
    ):
        left.plot(speed, y, label=label, color=color, linewidth=2.1)
    left.set(
        xlabel="Speed in the chosen static frame (v/c)",
        ylabel="Dimensionless response",
        title="One ideal moving body",
    )
    left.legend(frameon=False, fontsize=8)
    data = json.loads((out / "response_polynomials.json").read_text())
    periods = np.array([32, 64, 128, 256, 512, 1024, 2048, 4096])
    errors = np.zeros(len(periods))
    certified = np.zeros(len(periods))
    for case in data.values():

        def poly(coeff):
            return Poly([Q(x) for x in coeff])

        den = poly(case["denominator"])
        nums = [poly(p) for p in case["numerators_row_major"]]
        det = poly(case["regular_determinant"])
        for i, n in enumerate(periods):
            angle = 2 * np.pi / n
            x = np.expm1(1j * angle)
            factor = (angle / (2 * np.sin(angle / 2))) ** 2
            errors[i] = max(
                errors[i],
                max(
                    abs(factor * evaluate(p, x) / evaluate(den, x) - float(p[0]))
                    for p in nums
                ),
            )
            # 2 sin(pi/N) <= 2 pi/N < 44/(7N).
            upper = bounds(den, nums, Q(44, 7 * int(n)), det)
            certified[i] = (
                max(certified[i], float(upper)) if upper is not None else np.nan
            )
    right.loglog(
        periods, errors, "o-", color="#126769", label="Largest calculated difference"
    )
    right.loglog(periods, certified, "s--", color="#a04430", label="Proved upper bound")
    right.set(
        xlabel="Cells per period along the chosen axis",
        ylabel="Absolute entry difference",
        title="Stationary stress response",
    )
    right.legend(frameon=False, fontsize=8)
    for ax in (left, right):
        ax.spines[["right", "top"]].set_visible(False)
    fig.savefig(out / "response.svg", metadata={"Date": None})
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    draw(p.parse_args().out)
