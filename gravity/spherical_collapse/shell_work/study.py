"""Reproduce the finite-shell certificate and the solar light and source comparisons."""

import argparse
from fractions import Fraction as F
import json
from pathlib import Path

from gravity.orbits.mercury.orbit import precession
from gravity.solar_deflection.eclipse import ppn_limb, shift_arcsec
from .radio import radio_result
from .solar import solar_result
from .work import (
    boundary_loss,
    grid_certificate,
    ppn,
    relative_clock_squared,
    source_mass,
    surface_acceleration,
)


def contraction():
    """Two finite exterior records after the same cold shell contracts from radius 32 to 16."""
    old = source_mass(4, 32)
    cold = source_mass(4, 16)
    return dict(
        closed_mass=old,
        cooled_mass=cold,
        heat_load=boundary_loss(old, cold, 16, 10**18),
        detected_energy=boundary_loss(old, cold, 64, 10**18),
        free_fall_change=(old - cold) / 64**2,
        clock_ratio_squared=[relative_clock_squared(m, 64, 128) for m in (old, cold)],
    )


def result():
    grid = [F(j * j, 32) for j in range(7)]
    candidates = {
        "quadratic": grid,
        "cubic": [v + F(j**3, 5000) for j, v in enumerate(grid)],
        "alternating": [v + F(j % 2, 1000) for j, v in enumerate(grid)],
        "zero_work": [F(j % 2, 25) for j in range(7)],
    }
    optics = {}
    for lam in (0, 1):
        beta, gamma = ppn(lam)
        optics[str(lam)] = dict(
            limb_arcsec=shift_arcsec(ppn_limb(gamma)),
            perihelion_arcsec_century=float(precession(beta, gamma)),
        )
    return dict(
        contraction=contraction(),
        material_acceleration=dict(
            dust=surface_acceleration(4, 16, 1, 0),
            supported=surface_acceleration(4, 16, 1, F(1, 768)),
        ),
        solar=solar_result(),
        radio=radio_result(),
        grid={
            k: grid_certificate(1, v, [5, F(11, 2), 6, F(13, 2)])
            for k, v in candidates.items()
        },
        classics=optics,
    )


def figure(d, path):
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D

    fit = d["radio"]["fits"]
    solar = d["solar"]["rates"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(10.8, 3.8), layout="constrained")
    a.axvline(0, color="0.5", lw=1)
    for i, (name, label) in enumerate(
        [
            ("corona_free", "Corrected positions"),
            ("shared_controls", "Shared control errors"),
            ("session_geometry_only", "Published session convention"),
            ("43GHz", "43 GHz alone"),
        ]
    ):
        f = fit[name]
        a.errorbar(
            1e4 * f["lambda_fit"],
            3 - i,
            xerr=1e4 * f["lambda_se"],
            fmt="o",
            color="#157365",
            capsize=3,
        )
    a.set(
        yticks=[3, 2, 1, 0],
        yticklabels=[
            "Corrected positions",
            "Shared control errors",
            "Session convention",
            "43 GHz alone",
        ],
        xlabel="Speed dependence of binding, λ  (× 10⁻⁴)",
        title="Radio bending near the Sun",
        ylim=(-0.65, 3.65),
    )
    for i, (case, v) in enumerate(solar.items()):
        y = 1 - i
        b.errorbar(
            v["observed"],
            y + 0.10,
            xerr=v["orbit_se"],
            fmt="o",
            color="#243d50",
            capsize=3,
        )
        b.plot(
            v["prediction_sensitivity"],
            [y - 0.12] * 2,
            color="#db905d",
            lw=4,
            solid_capstyle="butt",
        )
        b.scatter(v["predicted"], y - 0.12, marker="D", s=36, color="#b45521", zorder=3)
        b.scatter(
            v["rate_with_published_wind"],
            y - 0.12,
            marker="|",
            s=110,
            color="#713e40",
            zorder=3,
        )
    b.set(
        yticks=[1, 0],
        yticklabels=["EPM2019", "MESSENGER"],
        ylim=(-0.80, 1.42),
        xlim=(-12.35, -3.9),
        xlabel="Fractional solar GM rate  (10⁻¹⁴ per year)",
        title="Energy leaving the Sun",
    )
    b.legend(
        handles=[
            Line2D(
                [],
                [],
                marker="o",
                color="#243d50",
                ls="",
                label="Planetary tracking, 1 SE",
            ),
            Line2D([], [], marker="D", color="#b45521", ls="", label="Flux prediction"),
            Line2D([], [], color="#db905d", lw=3, label="Flux and infall sensitivity"),
            Line2D(
                [],
                [],
                marker="|",
                markersize=9,
                color="#713e40",
                ls="",
                label="Published wind alternative",
            ),
        ],
        loc="lower left",
        ncol=2,
        frameon=False,
        fontsize=8,
        columnspacing=0.8,
    )
    for ax in (a, b):
        ax.spines[["top", "right", "left"]].set_visible(False)
        ax.tick_params(axis="y", length=0)
        ax.grid(axis="x", alpha=0.12)
    fig.savefig(path, dpi=165)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", required=True, type=Path)
    parser.add_argument("--plot", action="store_true")
    opt = parser.parse_args()
    opt.out.mkdir(parents=True, exist_ok=True)
    d = result()
    (opt.out / "comparison.json").write_text(
        json.dumps(d, indent=2, default=str, allow_nan=False) + "\n"
    )
    if opt.plot:
        figure(d, opt.out / "solar_measurements.png")


if __name__ == "__main__":
    main()
