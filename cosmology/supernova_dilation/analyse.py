"""Compare a finite signal-transfer prediction with DES observer-date measurements."""

import argparse
import json
from collections import Counter
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import curve_fit, least_squares

ROOT = Path(__file__).resolve().parent
CENTRES = {"g": 473, "r": 642, "i": 784, "z": 926}


def published(out):
    t = pd.read_csv(ROOT / "inputs/widths.csv")
    t = t[(t.error > 0) & (t.error < t.width)].copy()
    assert not t.duplicated(["cid", "band"]).any()
    t["var"] = t.error**2
    sn = t.groupby("cid").agg(
        z=("z", "first"),
        width=("width", "mean"),
        var=("var", "sum"),
        n=("band", "size"),
    )
    sn["error"] = np.sqrt(sn["var"]) / sn.n
    sn.to_csv(out / "reference_widths.csv")
    coeff, cov = curve_fit(
        lambda x, b: x**b, 1 + sn.z, sn.width, sigma=sn.error, absolute_sigma=True
    )
    scan = pd.read_csv(ROOT / "inputs/dispersion.csv")
    avg = scan.groupby("exponent").median_scatter.mean()
    minima = {
        str(k): float(s.loc[s.median_scatter.idxmin(), "exponent"])
        for k, s in scan.groupby("band")
    }
    return (
        {
            "objects": len(sn),
            "bands": len(t),
            "b": float(coeff[0]),
            "se": float(np.sqrt(cov[0, 0])),
            "free_grid_min": float(avg.idxmin()),
            "band_min": minima,
        },
        sn,
        avg,
    )


def normalization_check(z, width, error):
    x = 1 + np.asarray(z)
    fixed, fcov = curve_fit(
        lambda x, b: x**b, x, width, sigma=error, absolute_sigma=True
    )
    free, vcov = curve_fit(
        lambda x, a, b: a * x**b, x, width, sigma=error, absolute_sigma=True
    )
    return {
        "n": len(x),
        "b_fixed": float(fixed[0]),
        "se_fixed": float(np.sqrt(fcov[0, 0])),
        "a_free": float(free[0]),
        "b_free": float(free[1]),
        "se_free": float(np.sqrt(vcov[1, 1])),
    }


def flux_model(t, params):
    amp, peak, rise, fall = params
    return amp * np.exp(-0.5 * ((t - peak) / np.where(t <= peak, rise, fall)) ** 2)


def measure(phot, peak_epoch):
    t = phot.mjd.to_numpy() - peak_epoch
    f = phot.flux.to_numpy()
    e = phot.error.to_numpy()
    valid = np.isfinite(t + f + e) & (e > 0) & (e <= 20) & (t >= -35) & (t <= 55)
    t, f, e = t[valid], f[valid], e[valid]
    if len(t) < 7:
        return "few epochs", None
    near = np.flatnonzero((t >= -16) & (t <= 18))
    if not len(near):
        return "no peak coverage", None
    i = near[np.argmax(f[near])]
    if f[i] <= 0:
        return "nonpositive peak", None
    scale = f[i]
    f, e = f / scale, e / scale
    bounds = ([0.02, -22, 2, 2], [10.0, 22, 65, 75])
    init = [1, t[i], 12, 19]
    use = np.ones(len(t), bool)
    for stage in range(2):
        if use.sum() < 7:
            return "few epochs", None
        fit = least_squares(
            lambda p, dates, flux, err: (flux_model(dates, p) - flux) / err,
            init,
            args=(t[use], f[use], e[use]),
            bounds=bounds,
            max_nfev=300,
        )
        if not fit.success or any(fit.active_mask):
            return "fit or boundary", None
        amp, peak, rise, fall = fit.x
        if stage == 0:
            use = (t >= peak - 1.9 * rise) & (t <= peak + 1.9 * fall)
            init = fit.x
    left = t[use] - peak
    if (
        (left < 0).sum() < 2
        or (left > 0).sum() < 2
        or min(left) > -0.85 * rise
        or max(left) < 0.85 * fall
    ):
        return "wing coverage", None
    centres = abs(left) < min(rise, fall)
    if not centres.any():
        return "no peak coverage", None
    snr = amp / np.median(e[use][centres])
    if snr < 6:
        return "peak SNR", None
    if np.linalg.matrix_rank(fit.jac) < 4:
        return "singular", None
    cov = np.linalg.inv(fit.jac.T @ fit.jac)
    chisq = float(fit.fun @ fit.fun) / (use.sum() - 4)
    width = np.sqrt(2 * np.log(2)) * (rise + fall)
    frac_err = np.sqrt(max(1, chisq) * (cov[2, 2] + 2 * cov[2, 3] + cov[3, 3])) / (
        rise + fall
    )
    if frac_err >= 0.30:
        return "width precision", None
    return "kept", (
        width,
        frac_err * width,
        snr,
        int(use.sum()),
        chisq,
        peak + peak_epoch,
        rise,
        fall,
    )


def direct_widths(out):
    data = pd.read_csv(ROOT / "inputs/events.csv")
    obs = pd.read_csv(ROOT / "inputs/photometry.csv.gz")
    curves = obs.groupby(["cid", "band"])
    cuts = Counter()
    rows = []
    for sn in data.itertuples():
        band = min(CENTRES, key=lambda b: abs(CENTRES[b] / (1 + sn.z) - 445))
        wave = CENTRES[band] / (1 + sn.z)
        if not 400 <= wave <= 490:
            cuts["wavelength"] += 1
            continue
        if (sn.cid, band) not in curves.groups:
            cuts["missing filter"] += 1
            continue
        label, res = measure(curves.get_group((sn.cid, band)), sn.peak)
        cuts[label] += 1
        if res:
            rows.append((sn.cid, band, sn.z, wave, sn.mass, sn.spec_ia, *res))
    cols = [
        "cid",
        "band",
        "z",
        "wave",
        "mass",
        "spec_ia",
        "width",
        "error",
        "peak_snr",
        "n_epochs",
        "reduced_chi2",
        "peak_mjd",
        "rise_days",
        "fall_days",
    ]
    measured = pd.DataFrame(rows, columns=cols)
    measured.to_csv(out / "observer_widths.csv", index=False)
    assert measured.cid.is_unique and sum(cuts.values()) == len(data)
    return measured, dict(cuts)


def regression(data, host=False, response="width"):
    x = np.column_stack([np.ones(len(data)), np.log1p(data.z), np.log(data.wave / 445)])
    if host:
        x = np.column_stack([x, data.mass.to_numpy() - 10])
    y = np.log(data[response].to_numpy())
    coeff = np.linalg.lstsq(x, y, rcond=None)[0]
    resid = y - x @ coeff
    bread = np.linalg.inv(x.T @ x)
    leverage = np.einsum("ij,jk,ik->i", x, bread, x)
    influence = (x @ bread) * (resid / (1 - leverage))[:, None]
    cov = influence.T @ influence
    return {
        "n": len(data),
        "b": float(coeff[1]),
        "se": float(np.sqrt(cov[1, 1])),
        "width445": float(np.exp(coeff[0])),
        "wavelength_slope": float(coeff[2]),
        "scatter_ln": float(np.std(resid, ddof=x.shape[1])),
    }


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    pub, sn, grid = published(out)
    data, cuts = direct_widths(out)
    selections = {
        "all": data,
        "420–470 nm": data[data.wave.between(420, 470)],
        "peak SNR ≥ 12": data[data.peak_snr >= 12],
        "spectroscopic Ia": data[data.spec_ia],
        "z < 0.8": data[data.z < 0.8],
        "host mass adjusted": data[data.mass.between(6, 13)],
    }
    res = {
        k: regression(v, host=(k == "host mass adjusted"))
        for k, v in selections.items()
    }
    # Paired, retrospective diagnostic. Each row uses the same object, filter and redshift.
    white = pd.read_csv(ROOT / "inputs/widths.csv")
    white = white[(white.error > 0) & (white.error < white.width)][
        ["cid", "band", "width", "error"]
    ].rename(columns={"width": "reference", "error": "reference_error"})
    pairs = data.merge(white, on=["cid", "band"], validate="one_to_one")
    pairs["ratio"] = pairs.width / pairs.reference
    pairs["rise_fall"] = pairs.rise_days / pairs.fall_days
    paired = {
        k: regression(pairs, response=k)
        for k in ["width", "reference", "ratio", "rise_fall"]
    }
    norm = {
        "published 1504": normalization_check(sn.z, sn.width, sn.error),
        "matched single band": normalization_check(
            pairs.z, pairs.reference, pairs.reference_error
        ),
    }
    stats = {
        "normalization": norm,
        "paired": paired,
        "reference": pub,
        "cuts": cuts,
        "direct": res,
        "min_z": float(data.z.min()),
        "max_z": float(data.z.max()),
        "band_counts": {str(k): int(v) for k, v in data.band.value_counts().items()},
    }
    (out / "summary.json").write_text(
        json.dumps(stats, ensure_ascii=False, indent=2, allow_nan=False) + "\n"
    )
    for name, value in stats.items():
        print(name, value)
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10, 3.8), layout="constrained")
    base = res["all"]
    adjusted = data.width / (data.wave / 445) ** base["wavelength_slope"]
    for b in CENTRES:
        m = data.band == b
        ax.scatter(data.z[m], adjusted[m], s=8, alpha=0.35, label=b)
    zs = np.linspace(data.z.min(), data.z.max(), 100)
    ax.plot(
        zs,
        base["width445"] * (1 + zs) ** base["b"],
        color="#18364a",
        label="Free exponent",
    )
    ax.set(
        xlabel="Spectroscopic redshift",
        ylabel="Observer width at 445 nm (days)",
        title="Widths from dated flux measurements",
    )
    ax.legend(ncol=3, fontsize=8)
    bx.plot(grid.index, grid.values, "o-", markersize=3, color="#21645f")
    bx.axvline(1, ls="--", color="#a54924", label="Finite transport prediction")
    bx.set(
        xlabel="Trial stretch exponent",
        ylabel="Mean of three median flux dispersions",
        title="Released reference-curve scan",
    )
    bx.legend(fontsize=8)
    fig.savefig(out / "duration.png", dpi=180)
    plt.close(fig)


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True, type=Path)
    main(ap.parse_args().out)
