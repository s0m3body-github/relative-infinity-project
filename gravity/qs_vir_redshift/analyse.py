"""Measure phase-dependent stellar velocities in the released QS Vir windows."""

import argparse
import csv
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.ndimage import correlate1d, gaussian_filter1d
from scipy.optimize import curve_fit, minimize

from .prediction import prediction
from .prepare import HERE, PERIOD, write_csv
from .profile_check import blue_flux_fits

C = 299792.458
MG = np.average(
    [4481.126, 4481.150, 4481.325], weights=10 ** np.array([0.7367, -0.5643, 0.5818])
)
LINES = {
    "mg": ("mg", MG),
    "na1": ("na", 8183.256),
    "na2": ("na", 8194.824),
    "k": ("k", 7698.9645),
}
VGRID = np.arange(-475.0, 477.0, 2.0)


def get_data(folder):
    with (folder / "exposures.csv").open() as f:
        rows = list(csv.DictReader(f))
    meta = {}
    for arm in ("blue", "red"):
        group = sorted(
            (r for r in rows if r["arm"] == arm), key=lambda r: int(r["index"])
        )
        meta[arm] = {
            k: np.array([float(r[k]) for r in group])
            for k in ("phase", "bary", "mjd", "year", "night", "seconds")
        }
        meta[arm]["id"] = np.array([r["id"] for r in group])
    return np.load(folder / "line_windows.npz"), meta


def line_scores(data, meta, line, width, telluric=True):
    """Compensated Gaussian profile against locally normalized flux. Positive is absorption."""
    key, rest = LINES[line]
    w, flux, err = (data[k].astype(float) for k in (key, key + "_flux", key + "_err"))
    flux[~np.isfinite(flux)] = 0
    median = np.median(flux, axis=1)
    noise = np.median(err, axis=1)
    snr = median / np.maximum(noise, 1e-10)
    normalized = np.clip(flux / np.maximum(median[:, None], 1e-6), -0.5, 2.5)
    step = np.median(np.diff(w)) * C / rest
    if telluric and key != "mg":
        for n in np.unique(meta["night"]):
            idx = meta["night"] == n
            template = np.median(normalized[idx & (snr > 3)], axis=0)
            smooth = gaussian_filter1d(template, 18 / step)
            transmission = np.maximum(template / np.maximum(smooth, 0.1), 0.45)
            normalized[idx] /= transmission
    radius = round((110 if key == "mg" else 165) / step)
    v = np.arange(-radius, radius + 1) * step
    kernel = np.exp(-0.5 * (v / width) ** 2)
    kernel -= kernel.mean()
    kernel /= np.sum(kernel[kernel > 0])
    corr = correlate1d(-normalized, kernel, axis=1, mode="nearest")
    score = []
    for profile, bary in zip(corr, meta["bary"]):
        # Optical velocity convention. Remove barycentric Doppler factor multiplicatively.
        sample = rest * (1 + VGRID / C) / (1 + bary / C)
        score.append(np.interp(sample, w, profile))
    weights = np.clip(snr, 0, 30) ** 2
    weights[(snr < 3) | ~np.isfinite(weights)] = 0
    return np.array(score), weights


def design(meta, idx, harmonic):
    phi = 2 * np.pi * meta["phase"][idx]
    fraction = meta["seconds"][idx] / (86400 * PERIOD)
    columns = [np.ones(len(phi))]
    for k in range(1, 2 + int(harmonic)):
        columns.extend(
            [
                np.sin(k * phi) * np.sinc(k * fraction),
                np.cos(k * phi) * np.sinc(k * fraction),
            ]
        )
    return np.column_stack(columns)


def fit(
    scores,
    weights,
    meta,
    selection,
    which,
    harmonic=False,
    eclipse=0.05,
    block_minutes=20,
):
    phi = meta["phase"]
    use = (selection & (weights > 0)).copy()
    if which == "mg":
        use &= (np.minimum(phi, 1 - phi) > eclipse) & (np.abs(phi - 0.5) > eclipse)
    X = design(meta, use, harmonic)
    values = scores[use] * weights[use, None] / np.mean(weights[use])
    coef = CubicSpline(VGRID, values.T, axis=0).c
    indices = np.arange(len(X))

    def evaluation(p):
        velocity = X @ p
        bins = np.clip(((velocity - VGRID[0]) / 2).astype(int), 0, len(VGRID) - 2)
        dx = velocity - VGRID[bins]
        a, b, c, d = coef[:, bins, indices]
        value = ((a * dx + b) * dx + c) * dx + d
        slope = (3 * a * dx + 2 * b) * dx + c
        return -np.sum(value), -X.T @ slope, slope, 6 * a * dx + 2 * b

    sign = -1 if which == "mg" else 1
    k0 = 139 if which == "mg" else 276
    bounds = [(-90, 120), (sign * k0 - 65, sign * k0 + 65), (-45, 45)] + (
        [(-35, 35)] * 2 if harmonic else []
    )
    solutions = []
    for g in (-20, 20, 60):
        start = [g, sign * k0, 0] + ([0, 0] if harmonic else [])
        result = minimize(
            lambda p: evaluation(p)[:2],
            start,
            jac=True,
            method="L-BFGS-B",
            bounds=bounds,
            options={"ftol": 1e-14, "gtol": 1e-10},
        )
        if result.success:
            solutions.append(result)
    if not solutions:
        raise RuntimeError("Orbital profile fit did not converge")
    p = min(solutions, key=lambda r: r.fun).x
    if any(min(z - l, h - z) < 0.001 for z, (l, h) in zip(p, bounds)):
        raise ValueError(f"Velocity search hit boundary {which} {p}")
    _, _, slopes, curves = evaluation(p)
    inv = np.linalg.inv(-X.T @ (curves[:, None] * X))
    influence = (X * slopes[:, None]) @ inv.T
    # Both arms use the identical UTC block boundaries even if exposures do not coincide.
    blocks = np.floor(
        (meta["mjd"][use] + meta["seconds"][use] / 172800) * (1440 / block_minutes)
    ).astype(int)
    grouped = {b: influence[blocks == b].sum(axis=0) for b in np.unique(blocks)}
    return p, grouped, use


def run_pair(cache, meta, selection, label, variant="baseline"):
    mkey = "mg_wide" if variant == "wide" else "mg"
    rkey = {
        "single8183": "na1",
        "single8195": "na2",
        "potassium": "k",
        "uncorrected": "na_raw",
        "wide": "na_wide",
    }.get(variant, "na")
    estimates, groups, counts = [], [], []
    for arm, key, line in (("blue", mkey, "mg"), ("red", rkey, "red")):
        p, g, use = fit(
            *cache[key],
            meta[arm],
            selection(meta[arm]),
            line,
            variant == "harmonic",
            eclipse=0.08 if variant == "wider_mask" else 0.05,
            block_minutes=40 if variant == "long_blocks" else 20,
        )
        estimates.append(p)
        groups.append(g)
        counts.append(use.sum())
    pm, pr = estimates
    blocks = sorted(groups[0].keys() | groups[1].keys())
    B = np.array(
        [
            np.r_[
                groups[0].get(b, np.zeros(len(pm))), groups[1].get(b, np.zeros(len(pr)))
            ]
            for b in blocks
        ]
    )
    cov = B.T @ B * len(B) / (len(B) - 1)
    D = np.zeros(B.shape[1])
    D[0] = 1
    D[len(pm)] = -1
    row = {
        "sample": label,
        "variant": variant,
        "n_mg": int(counts[0]),
        "n_red": int(counts[1]),
        "blocks": len(B),
        "gamma_mg": pm[0],
        "gamma_red": pr[0],
        "delta": pm[0] - pr[0],
        "se": np.sqrt(D @ cov @ D),
        "K_mg": np.hypot(*pm[1:3]),
        "K_red": np.hypot(*pr[1:3]),
    }
    return row, {"parameters": np.r_[pm, pr].tolist(), "covariance": cov.tolist()}


def sky_offsets(data, meta):
    w, flux = data["sky"], data["sky_flux"]
    v = (w / 6300.304 - 1) * C

    def profile(x, b, a, mu, s):
        return b + a * np.exp(-0.5 * ((x - mu) / s) ** 2)

    rows = []
    for n in np.unique(meta["night"]):
        idx = meta["night"] == n
        spectra = flux[idx]
        peak = np.max(spectra, axis=1) - np.median(spectra, axis=1)
        ok = peak > 0
        p = np.median(
            (spectra[ok] - np.median(spectra[ok], axis=1)[:, None]) / peak[ok, None],
            axis=0,
        )
        params, _ = curve_fit(
            profile, v, p, p0=[0, 1, 0, 5], bounds=([-1, 0, -20, 1], [1, 2, 20, 20])
        )
        rows.append(
            {
                "night": int(n),
                "spectra": int(sum(ok)),
                "offset": params[2],
                "sigma": params[3],
            }
        )
    return rows


def run(data_dir, out):
    out.mkdir(parents=True, exist_ok=True)
    data, meta = get_data(data_dir)
    cache = {}
    for tag, width, correction in [
        ("", 66, True),
        ("_raw", 66, False),
        ("_wide", 82, True),
    ]:
        for line in ("na1", "na2"):
            cache[line + tag] = line_scores(data, meta["red"], line, width, correction)
        a, w1 = cache["na1" + tag]
        b, w2 = cache["na2" + tag]
        cache["na" + tag] = ((a + b) / 2, np.minimum(w1, w2))
    for name, width in [("mg", 31), ("mg_wide", 42)]:
        cache[name] = line_scores(data, meta["blue"], "mg", width)
    cache["k"] = line_scores(data, meta["red"], "k", 66)
    rows, covariances = [], {}
    for year in (2013, 2014):
        for variant in (
            "baseline",
            "single8183",
            "single8195",
            "potassium",
            "uncorrected",
            "wide",
            "wider_mask",
            "harmonic",
            "long_blocks",
        ):
            r, cov = run_pair(
                cache, meta, lambda m, year=year: m["year"] == year, str(year), variant
            )
            rows.append(r)
            covariances[str(year) + "_" + variant] = cov
    for n in np.unique(meta["blue"]["night"]):
        r, cov = run_pair(cache, meta, lambda m, n=n: m["night"] == n, str(int(n)))
        rows.append(r)
        covariances[str(int(n))] = cov
    write_csv(out / "fits.csv", rows)
    (out / "fit_covariance.json").write_text(json.dumps(covariances, indent=2) + "\n")
    write_csv(out / "red_sky.csv", sky_offsets(data, meta["red"]))
    pred = prediction(out)
    write_csv(
        out / "blue_flux_fits.csv",
        blue_flux_fits(data, meta["blue"], covariances, MG, PERIOD, C),
    )
    phase_curves(cache, meta, covariances, out)
    shared_orbit(covariances, out)
    plot(rows, pred, out)
    for r in rows:
        print(
            r["sample"],
            r["variant"],
            *[round(r[k], 2) for k in ("delta", "se", "K_mg", "K_red")],
        )
    return rows


def shared_orbit(covariances, out):
    """Sensitivity of the leading WD term if these same line amplitudes set its mass."""
    rows = []
    r_w = 0.01068 / 1.253
    denom = C * r_w * np.sin(np.radians(77.7)) ** 2
    for year in ("2013", "2014"):
        for variant in ("baseline", "potassium"):
            rec = covariances[year + "_" + variant]
            p = np.array(rec["parameters"])
            cov = np.array(rec["covariance"])
            kw, kr = np.hypot(*p[1:3]), np.hypot(*p[4:6])
            gradient = np.r_[
                0, kr / denom * p[1:3] / kw, 0, (kw + 2 * kr) / denom * p[4:6] / kr
            ]
            diff = np.array([1, 0, 0, -1, 0, 0])
            rows.append(
                {
                    "year": year,
                    "tracer": variant,
                    "leading_wd": kr * (kr + kw) / denom,
                    "se_amp_only": np.sqrt(gradient @ cov @ gradient),
                    "cov_with_delta": diff @ cov @ gradient,
                    "se_delta_minus_wd": np.sqrt(
                        (diff - gradient) @ cov @ (diff - gradient)
                    ),
                    "se_if_independent": np.sqrt(
                        diff @ cov @ diff + gradient @ cov @ gradient
                    ),
                }
            )
    write_csv(out / "shared_orbit.csv", rows)


def phase_curves(cache, meta, covs, out):
    rows = []
    fig, axes = plt.subplots(
        2, 1, sharex=True, sharey=True, figsize=(7.3, 4.5), layout="constrained"
    )
    for ax, year in zip(axes, (2013, 2014)):
        for key, arm, variant, colour in [
            ("mg", "blue", "baseline", "#414454"),
            ("na", "red", "baseline", "#ba5437"),
            ("k", "red", "potassium", "#166073"),
        ]:
            m = meta[arm]
            scores, weights = cache[key]
            sel = (m["year"] == year) & (weights > 0)
            if key == "mg":
                phi = m["phase"]
                sel &= (np.minimum(phi, 1 - phi) > 0.05) & (np.abs(phi - 0.5) > 0.05)
            p = covs[str(year) + "_" + variant]["parameters"]
            model = design(m, sel, False) @ np.array(p[:3] if key == "mg" else p[3:])
            offsets = np.arange(-40.0, 40.25, 0.25)
            phase = m["phase"][sel]
            for j in range(12):
                choice = (phase >= j / 12) & (phase < (j + 1) / 12)
                if choice.sum() < 3:
                    continue
                curve = np.average(
                    [
                        np.interp(mu + offsets, VGRID, score)
                        for mu, score in zip(model[choice], scores[sel][choice])
                    ],
                    weights=weights[sel][choice],
                    axis=0,
                )
                best = offsets[np.argmax(curve)]
                rows.append(
                    {
                        "year": year,
                        "line": key,
                        "phase": np.mean(phase[choice]),
                        "n": choice.sum(),
                        "residual": best,
                        "at_boundary": bool(abs(best) == 40),
                    }
                )
            pts = [r for r in rows if r["year"] == year and r["line"] == key]
            ax.plot(
                [r["phase"] for r in pts],
                [r["residual"] for r in pts],
                marker="o",
                ms=3,
                lw=1,
                color=colour,
                label={"mg": "Mg II", "na": "Na I", "k": "K I"}[key],
            )
        ax.axhline(0, lw=0.7, color="gray")
        ax.set_title(str(year), loc="left", fontsize=10)
        ax.set_ylabel("Residual (km/s)")
    axes[0].legend(ncol=3, loc="upper right", frameon=False)
    axes[1].set_xlabel("Orbital phase from white-dwarf eclipse")
    fig.savefig(out / "phase_residuals.svg")
    fig.savefig(out / "phase_residuals.pdf")
    plt.close(fig)
    write_csv(out / "phase_residuals.csv", rows)


def plot(rows, pred, out):
    fig, ax = plt.subplots(figsize=(7.6, 4.4), layout="constrained")
    variants = ["baseline", "single8183", "single8195", "potassium", "wide", "harmonic"]
    for i, (year, col) in enumerate([("2013", "#166073"), ("2014", "#ba5437")]):
        vals = [
            next(r for r in rows if r["sample"] == year and r["variant"] == v)
            for v in variants
        ]
        ax.errorbar(
            [r["delta"] for r in vals],
            np.arange(len(vals)) + (i - 0.5) * 0.23,
            xerr=[r["se"] for r in vals],
            fmt="o",
            capsize=2,
            color=col,
            label=year,
        )
    ax.axvline(pred, color="black", lw=1.5, label="Common shell prediction")
    ax.axvspan(
        47.6 - 1.2,
        47.6 + 1.2,
        color="gray",
        alpha=0.18,
        label="Published measurement ±1σ",
    )
    ax.set_yticks(
        range(6),
        [
            "Na doublet",
            "Na 8183",
            "Na 8195",
            "K 7699",
            "Wider profiles",
            "Second harmonic",
        ],
    )
    ax.invert_yaxis()
    ax.set_xlabel("White dwarf minus red dwarf (km/s)")
    ax.legend(ncol=2, loc="upper center", bbox_to_anchor=(0.50, -0.17), frameon=False)
    fig.savefig(out / "comparison.svg")
    fig.savefig(out / "comparison.pdf")
    plt.close(fig)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--inputs", type=Path, default=HERE / "inputs")
    p.add_argument("--out", type=Path, default=HERE / "results")
    args = p.parse_args()
    run(args.inputs, args.out)
