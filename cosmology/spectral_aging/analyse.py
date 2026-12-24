"""Calibrated spectral-aging test using published epochs and held-out spectra."""

import argparse
import json
from fractions import Fraction as Q
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import brentq, minimize_scalar
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
INPUT = HERE / "inputs"


def rate_exact(group):
    t = [Q(x) for x in group.jd2450000]
    y = [Q(x) for x in group.age]
    w = [1 / Q(x) ** 2 for x in group.error]
    tm = sum(a * b for a, b in zip(w, t)) / sum(w)
    ym = sum(a * b for a, b in zip(w, y)) / sum(w)
    xx = sum(a * (b - tm) ** 2 for a, b in zip(w, t))
    xy = sum(a * (b - tm) * (c - ym) for a, b, c in zip(w, t, y))
    return xy / xx, 1 / xx


def amplitude(data, b):
    g = (1 + data.z.to_numpy()) ** (-b)
    v = data.error.to_numpy() ** 2
    var = 1 / np.sum(g * g / v)
    return var * np.sum(g * data.rate / v), var


def heldout(near, far, b):
    a, var = amplitude(near, b)
    g = (1 + far.z.to_numpy()) ** (-b)
    diff = far.rate.to_numpy() - a * g
    cov = np.diag(far.error**2) + var * np.outer(g, g)
    stat = diff @ np.linalg.solve(cov, diff)
    return {
        "A": a,
        "A_se": np.sqrt(var),
        "chi2": stat,
        "df": len(far),
        "p": chi2.sf(stat, len(far)),
    }


def paper_test(out):
    tab = pd.read_csv(INPUT / "rates.csv")
    near = tab[tab.z < 0.1].copy()
    epochs = pd.read_csv(INPUT / "epochs.csv", dtype=str)
    far = tab[tab.z > 0.1].copy()
    rows = []
    for n, group in epochs.groupby("name", sort=False):
        slope, variance = rate_exact(group)
        rows.append(
            (
                n,
                len(group),
                str(slope),
                str(variance),
                float(slope),
                float(variance) ** 0.5,
            )
        )
    slopes = pd.DataFrame(
        rows,
        columns=["name", "epochs", "exact_rate", "exact_variance", "rate", "error"],
    )
    far = far.rename(columns={"rate": "printed_rate", "error": "printed_error"}).merge(
        slopes, on="name"
    )
    a, var = amplitude(near, 1)
    far["prediction"] = a / (1 + far.z)
    far["residual"] = far.rate - far.prediction
    far.to_csv(out / "epoch_rates.csv", index=False)
    g = 1 / (1 + far.z.to_numpy())
    pd.DataFrame(
        np.diag(far.error**2) + var * np.outer(g, g), index=far.name, columns=far.name
    ).to_csv(out / "predictive_covariance.csv")
    checks = {}
    for r in near.itertuples():
        train = near[near.name != r.name]
        aa, v = amplitude(train, 1)
        checks[r.name] = (r.rate - aa / (1 + r.z)) / np.sqrt(
            r.error**2 + v / (1 + r.z) ** 2
        )
    data = pd.concat([near, far], ignore_index=True)

    def objective(b):
        aa, _ = amplitude(data, b)
        return np.sum(((data.rate - aa / (1 + data.z) ** b) / data.error) ** 2)

    opt = minimize_scalar(objective, bounds=(-2, 3), method="bounded")
    intercept = opt.x

    def profile_interval(delta):
        return [
            brentq(lambda b: objective(b) - opt.fun - delta, *br)
            for br in [(-2, intercept), (intercept, 3)]
        ]

    res = {str(b): heldout(near, far, b) for b in [0, 0.866, 1]}
    res["joint_b"] = [intercept, *profile_interval(1)]
    res["joint_b_95"] = profile_interval(chi2.ppf(0.95, 1))
    res["unit_A_exponent"] = {}

    def fixed_objective(b, subset):
        return np.sum(((subset.rate - (1 + subset.z) ** (-b)) / subset.error) ** 2)

    for label, subset in [("all", data), ("distant", far)]:
        res["unit_A_exponent"][label] = minimize_scalar(
            fixed_objective, args=(subset,), bounds=(-2, 3), method="bounded"
        ).x
    res["max_table_rate_difference"] = float(max(abs(far.rate - far.printed_rate)))
    res["max_table_error_difference"] = float(max(abs(far.error - far.printed_error)))
    res["near_loo_rms"] = np.sqrt(np.mean(np.array(list(checks.values())) ** 2))
    res["host_redshift_only"] = heldout(
        near, far[~far.name.isin(["b027", "2006tk", "2007tg"])], 1
    )
    res["near_chi2"] = np.sum(((near.rate - a / (1 + near.z)) / near.error) ** 2)
    return near, far, res


def correlations(targets, templates):
    """Pearson score on the common finite bins for every flux/template pair."""
    ma = np.isfinite(targets).astype(float)
    mb = np.isfinite(templates).astype(float)
    a = np.nan_to_num(targets)
    b = np.nan_to_num(templates)
    n = ma @ mb.T
    sa = a @ mb.T
    sb = ma @ b.T
    num = a @ b.T - sa * sb / n
    var = (a * a @ mb.T - sa**2 / n) * (ma @ (b * b).T - sb**2 / n)
    score = num / np.sqrt(np.maximum(var, 1e-20))
    return np.where(n >= 0.75 * a.shape[1], score, -np.inf)


def rank_donors():
    # No epoch, target age, observing date or identifier is supplied to the matcher.
    targets = np.load(INPUT / "target_features.npz")["features"]
    with np.load(INPUT / "templates.npz") as data:
        bank, phase, names = data["features"], data["ages"], data["donors"]
    score = correlations(targets, bank)
    donors = np.unique(names)
    best = np.zeros((len(targets), len(donors)))
    age = np.zeros_like(best)
    for i, donor in enumerate(donors):
        indices = np.flatnonzero(names == donor)
        index = indices[np.argmax(score[:, indices], axis=1)]
        best[:, i] = score[np.arange(len(targets)), index]
        age[:, i] = phase[index]
    ranked = np.argsort(-best, axis=1, kind="stable")
    return ranked, np.take_along_axis(age, ranked, axis=1), best.max(axis=1)


def direct(out):
    ranked, age, best = rank_donors()
    meta = pd.read_csv(INPUT / "spectra.csv")
    meta["best_corr"] = best
    meta["estimated_age"] = np.median(age[:, :5], axis=1)
    meta["accepted"] = best >= 0.45
    meta.to_csv(out / "blind_ages.csv", index=False)
    linear = []
    objects = []
    for name, g in meta[meta.accepted].groupby("name"):
        t = g.mjd.to_numpy()
        if len(t) < 2 or t.max() - t.min() < 10:
            continue
        centred = t - t.mean()
        row = np.zeros(len(meta))
        row[g.index] = centred / (centred @ centred)
        linear.append(row)
        objects.append(
            (name, g.z.iloc[0], g["sample"].iloc[0], len(t), t.max() - t.min())
        )
    slopes = np.array(linear)
    obj = pd.DataFrame(objects, columns=["name", "z", "sample", "epochs", "span_days"])
    obj["rate"] = slopes @ meta.estimated_age
    obj.to_csv(out / "blind_rates.csv", index=False)
    z = obj.z.to_numpy()
    near = obj["sample"].to_numpy() == "near"
    far = ~near
    fix = [0, 0.866, 1]
    factors = (1 + z[:, None]) ** np.array(fix)[None, :]

    def contrasts(r, n, f):
        e = r[:, None] * factors
        return e[f].mean(axis=0) - e[n].mean(axis=0)

    def index_for_k(k):
        return contrasts(slopes @ np.median(age[:, :k], axis=1), near, far).tolist()

    rng = np.random.default_rng(708355)
    reps = 2000
    donor_reps = []
    all_reps = []
    brates = []
    ni, fi = np.flatnonzero(near), np.flatnonzero(far)
    # The third item in the top five gives their median only after sorting
    # their *ages*. Preserve repeated bootstrap donor draws when selecting five.
    for _ in range(reps):
        freq = np.bincount(
            rng.integers(ranked.shape[1], size=ranked.shape[1]),
            minlength=ranked.shape[1],
        )
        count = freq[ranked].cumsum(axis=1)
        cols = np.stack([np.argmax(count >= k, axis=1) for k in range(1, 6)], axis=1)
        phases = np.median(np.take_along_axis(age, cols, axis=1), axis=1)
        rates = slopes @ phases
        brates.append(rates)
        donor_reps.append(contrasts(rates, near, far))
        all_reps.append(
            contrasts(rates, rng.choice(ni, len(ni)), rng.choice(fi, len(fi)))
        )
    full = np.array(all_reps)
    donor = np.array(donor_reps)
    pd.DataFrame(np.cov(np.array(brates).T), index=obj.name, columns=obj.name).to_csv(
        out / "donor_rate_covariance.csv"
    )
    baseline = contrasts(obj.rate.to_numpy(), near, far)
    tests = {}
    for i, b in enumerate(fix):
        # Basic bootstrap CI around observed contrast; explicitly retain centering correction.
        q = np.quantile(full[:, i], [0.025, 0.975])
        tests[str(b)] = {
            "contrast": baseline[i],
            "se": full[:, i].std(ddof=1),
            "donor_se": donor[:, i].std(ddof=1),
            "interval": (2 * baseline[i] - q[::-1]).tolist(),
            "bootstrap_mean": full[:, i].mean(),
        }
    far_loo = [contrasts(obj.rate.to_numpy(), near, fi[fi != i])[-1] for i in fi]
    # Test the local age calibration on each held-out explosion with a free age origin.
    residuals = []
    for i in ni:
        other = ni[ni != i]
        scale = np.mean(obj.rate.to_numpy()[other] * (1 + z[other]))
        g = meta[(meta.name == obj.name[i]) & meta.accepted]
        resid = g.estimated_age - scale * g.mjd / (1 + z[i])
        residuals.extend(resid - resid.mean())
    res = {
        "near_loo_age_rms_days": float(np.sqrt(np.mean(np.square(residuals)))),
        "far_loo_contrast_range_b1": [min(far_loo), max(far_loo)],
        "n_near": int(near.sum()),
        "n_far": int(far.sum()),
        "accepted_spectra": int(meta.accepted.sum()),
        "fitted_near_epochs": int(obj.loc[near, "epochs"].sum()),
        "fitted_far_epochs": int(obj.loc[far, "epochs"].sum()),
        "near_A": float(np.mean(obj.rate[near] * (1 + obj.z[near]))),
        "far_A": float(np.mean(obj.rate[far] * (1 + obj.z[far]))),
        "k_sensitivity": {str(k): index_for_k(k) for k in [3, 5, 9]},
        "tests": tests,
    }
    return res


def main(out):
    out.mkdir(exist_ok=True, parents=True)
    near, far, primary = paper_test(out)
    secondary = direct(out)
    summary = {"published_epochs": primary, "blind_features": secondary}
    (out / "summary.json").write_text(
        json.dumps(summary, indent=2, allow_nan=False) + "\n"
    )
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(10.2, 3.9), layout="constrained")
    z = np.linspace(0, 0.65, 160)
    for b, style, c in [
        (0, ":", "#95503d"),
        (0.866, "--", "#a47923"),
        (1, "-", "#206062"),
    ]:
        a = primary[str(b)]["A"]
        ax.plot(z, a / (1 + z) ** b, style, c=c, label=f"b = {b}")
    ax.errorbar(
        near.z,
        near.rate,
        yerr=near.error,
        fmt=".",
        alpha=0.45,
        color="#52535b",
        label="Nearby calibration",
    )
    ax.errorbar(
        far.z,
        far.rate,
        yerr=far.error,
        fmt="o",
        ms=4,
        color="#223d64",
        label="Distant spectra",
    )
    ax.set(
        xlabel="Redshift",
        ylabel="Spectral days per observer day",
        title="Published ages, nearby calibration",
    )
    ax.legend(fontsize=7, ncol=2)
    for i, b in enumerate([0, 0.866, 1]):
        s = secondary["tests"][str(b)]
        l, h = s["interval"]
        bx.plot([l, h], [i, i], lw=2, c="#206062")
        bx.plot(s["contrast"], i, "o", color="#123c52")
    bx.axvline(0, ls="--", c="gray")
    bx.set_yticks(range(3), ["0", "0.866", "1"])
    bx.set(
        xlabel="Distant minus nearby, stretch-corrected rate",
        ylabel="Fixed exponent b",
        title="Date-blind flux fits, 95% bootstrap intervals",
        ylim=(-0.5, 2.5),
    )
    fig.savefig(out / "spectral_aging.png", dpi=190)
    plt.close(fig)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, required=True)
    main(ap.parse_args().out)
