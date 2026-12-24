"""Predict the central return from spectral shifts and from masked chevron wings."""

import argparse
from fractions import Fraction as Q
from pathlib import Path

import numpy as np
from scipy.optimize import least_squares, brentq

from foundations.local_dynamics.phase_carrier.study import save, table
from quantum.energy_exchange.detuning.analyse import observed, rms
from simulator.energy_path import dimer_quadratures

HERE = Path(__file__).resolve().parent
EX = HERE.parents[2] / "quantum/energy_exchange"


def infer_gap(detuning, shift, alpha=200, convention="bare"):
    """Return the resonant doublet gap in MHz for the two-excitation Duffing model."""

    def g2(d):
        return shift * (d + shift) * (d + alpha - shift) / (2 * (alpha - 2 * shift))

    if convention == "bare":
        d = detuning
    elif convention == "fixed cavity":
        d = brentq(lambda z: z + g2(z) / detuning - detuning, 0, detuning)
    elif convention == "two dressed":
        d = brentq(lambda z: z * z + 4 * g2(z) - detuning**2, 0, detuning)
    else:
        raise ValueError(convention)
    return 2 * np.sqrt(g2(d))


def spectrum(out):
    primary = table(HERE / "data/dispersive.csv")
    forecasts = {}
    rows = []
    for convention in ("bare", "fixed cavity", "two dressed"):
        for alpha in (180, 200, 220):
            values = []
            for r in primary:
                d, c = map(float, (r["detuning_MHz"], r["shift_MHz"]))
                f = infer_gap(d, c, alpha, convention)
                f_charge = f * np.sqrt(
                    (5740 + alpha) / (1000 * float(r["transmon_GHz"]) + alpha)
                )
                values.append(f)
                rows.append(
                    dict(
                        **r,
                        alpha=alpha,
                        convention=convention,
                        gap_MHz=f,
                        charge_scaled_MHz=f_charge,
                        second_order_MHz=np.sqrt(2 * c * d * (d + alpha) / alpha),
                        turns=f * 0.396,
                        complete=int(f * 0.396),
                        nearest=round(f * 0.396),
                    )
                )
                if convention == "bare" and alpha == 200:
                    forecasts["shift " + r["point"]] = f
            forecasts[f"{convention} median {alpha}"] = np.median(values)
    forecasts["design 2g"] = 14.88
    forecasts["earlier crossing"] = 14.60
    forecasts["published target rate"] = 13.3
    save(out / "dispersive_inversions.csv", rows)
    return forecasts


def basis(t, f, finite=False):
    if finite:
        q = Q(str(round(float(f), 10)))
        cs = np.array(
            [list(map(float, dimer_quadratures(q / 2000, int(v)))) for v in t]
        )
    else:
        angle = 2 * np.pi * f * t / 1000
        cs = np.column_stack((np.cos(angle), np.sin(angle)))
    return np.column_stack((np.ones_like(t), t / 1000, np.exp(-t[:, None] / 1500) * cs))


def wing_model(settings, t, shots, halfwidth=6, side="both"):
    # Raw setting spacing 0.0025; use integer indices to fix mask boundaries.
    center_idx = np.flatnonzero(np.isclose(settings, 0.47)).item()
    idx = np.arange(len(settings)) - center_idx
    wing = (abs(idx) >= halfwidth) & (settings >= 0.399999) & (settings <= 0.550001)
    if side != "both":
        wing &= (idx < 0) if side == "left" else (idx > 0)
    early = t <= 196
    freq = observed(t[early], shots[wing][:, early])[..., 0]
    x = settings[wing]

    def dispersion(param, z):
        f0, slope, at = param
        return np.hypot(f0, slope * (z - at))

    fit = least_squares(
        lambda p: dispersion(p, x) - freq,
        [13, 265, 0.47],
        bounds=([5, 20, 0.4], [35, 600, 0.55]),
        xtol=1e-13,
        ftol=1e-13,
        gtol=1e-13,
    )
    assert fit.success
    pars = fit.x
    return (
        pars,
        dispersion(pars, settings),
        np.polyval(np.polyfit(x - 0.47, freq, 2), settings - 0.47),
        wing,
        freq,
    )


def four_setting_curve(wing_sq, j, x, ic):
    inner = (wing_sq[j] + wing_sq[-j]) / 2
    outer = (wing_sq[2 * j] + wing_sq[-2 * j]) / 2
    center_sq = (4 * inner - outer) / 3
    u = x[ic + j] - x[ic]
    slope = (wing_sq[j] - wing_sq[-j]) / (2 * u)
    curvature = (outer - inner) / (3 * u**2)
    test_sq = center_sq + slope * (x - x[ic]) + curvature * (x - x[ic]) ** 2
    assert min(test_sq) > 0
    return np.sqrt(test_sq), curvature


def study(out):
    out.mkdir(exist_ok=True, parents=True)
    rates = spectrum(out)
    a = np.loadtxt(EX / "detuning/data/swap_counts.csv", delimiter=",", skiprows=1)
    x = np.unique(a[:, 0])
    t = np.unique(a[:, 1])
    blocks = a[:, 2:].reshape(len(x), len(t), 10) / 200
    ic = np.flatnonzero(np.isclose(x, 0.47)).item()
    train = blocks[:, :, :5].mean(2)
    test = blocks[:, :, 5:].mean(2)
    # Count guaranteed alternations in the target readout without fitting a wave.
    # A radius 62/1000 bounds all 50 binomial means with >=95% coverage
    # by Hoeffding + the union bound, conditional on independent shots.
    observations = []
    last = None
    for i, duration in enumerate(t):
        hits = int(round(1000 * test[ic, i]))
        counts = np.rint(200 * blocks[ic, i, 5:]).astype(int)
        side = 1 if hits - 62 > 500 else (-1 if hits + 62 < 500 else 0)
        change = side != 0 and side != last
        if side:
            last = side
        observations.append(
            dict(
                ns=duration,
                hits=hits,
                shots=1000,
                lo=max(0, hits - 62) / 1000,
                hi=min(1000, hits + 62) / 1000,
                side=side,
                first_of_run=change,
                five_block_min=min(counts) / 200,
                five_block_max=max(counts) / 200,
            )
        )
    save(out / "observed_alternations.csv", observations)
    early = t <= 196
    late = ~early
    p, f, quadratic, wing, measured = wing_model(x, t, train)
    save(
        out / "wing_rates.csv",
        [
            dict(
                setting=z, early_rate_MHz=o, predicted_MHz=pred, minus_observed=pred - o
            )
            for z, o, pred in zip(x[wing], measured, f[wing], strict=True)
        ],
    )
    # Eliminate crossing, slope, and coupling from the quadratic identity
    # for the squared frequency. Pair offsets use units of the grid spacing.
    wing_sq = dict(zip(np.flatnonzero(wing) - ic, measured**2, strict=True))
    stencils = []
    for j in range(6, 15):
        trial, curvature = four_setting_curve(wing_sq, j, x, ic)
        if j == 6:
            four = trial
        stencils.append(
            dict(
                offset=x[ic + j] - x[ic],
                rate_MHz=trial[ic],
                turns=trial[ic] * 0.396,
                squared_curvature=curvature,
                odd_mismatch_MHz2=wing_sq[2 * j]
                - wing_sq[-2 * j]
                - 2 * (wing_sq[j] - wing_sq[-j]),
            )
        )
    save(out / "four_setting_checks.csv", stencils)
    reverse = []
    for r in table(HERE / "data/dispersive.csv"):
        d = float(r["detuning_MHz"])
        chi = float(r["shift_MHz"])
        g = four[ic] / 2
        for convention in ("bare", "fixed cavity", "two dressed"):
            bare = {
                "bare": d,
                "fixed cavity": d - g * g / d,
                "two dressed": np.sqrt(d * d - 4 * g * g),
            }[convention]
            h2 = np.diag([0.0, -bare, -2 * bare - 200]) + np.sqrt(2) * g * (
                np.eye(3, k=1) + np.eye(3, k=-1)
            )
            predicted = -bare - np.linalg.eigvalsh(h2)[1]
            reverse.append(
                dict(
                    point=r["point"],
                    convention=convention,
                    observed_MHz=chi,
                    predicted_MHz=predicted,
                    minus_observed=predicted - chi,
                )
            )
    save(out / "reverse_shifts.csv", reverse)
    sensitivities = []
    for label, width, side, iy in [
        ("primary", 6, "both", train),
        ("narrow mask", 4, "both", train),
        ("wide mask", 8, "both", train),
        ("left", 6, "left", train),
        ("right", 6, "right", train),
    ] + [
        (f"omit block {i+1}", 6, "both", (5 * train - blocks[:, :, i]) / 4)
        for i in range(5)
    ]:
        pars, gaps, poly, _, _ = wing_model(x, t, iy, width, side)
        sensitivities.append(
            dict(
                setting=label,
                gap_MHz=pars[0],
                slope=pars[1],
                crossing=pars[2],
                target_MHz=gaps[ic],
                polynomial_target_MHz=poly[ic],
            )
        )
    save(out / "wing_sensitivity.csv", sensitivities)
    rates.update(
        {"four settings": four[ic], "wings": f[ic], "quadratic wings": quadratic[ic]}
    )
    cfg = next(
        r
        for r in table(EX / "phase_current/results/swap_scores.csv")
        if r["split"] == "time_forward" and r["k"] == "0"
    )
    rates["original early center"] = float(cfg["fit_MHz"])
    base, drift, amp, phi = map(
        float, [cfg[k] for k in ("offset", "drift_per_us", "amplitude", "phase_rad")]
    )
    old = np.array([base, drift, amp * np.cos(phi), -amp * np.sin(phi)])
    prior = basis(t, rates["original early center"]) @ old
    rec = []
    scores = []
    for name, rate in rates.items():
        b = basis(t, rate)
        coeff = np.linalg.lstsq(b[early], train[ic, early], rcond=None)[0]
        pred = basis(t, rate, True) @ coeff
        standard = b @ coeff
        fixed = b @ old
        obs = test[ic, late]
        scores.append(
            dict(
                calibration=name,
                rate_MHz=rate,
                turns=rate * 0.396,
                complete=int(rate * 0.396),
                nearest=round(rate * 0.396),
                heldout_rms=rms(pred[late] - obs),
                fixed_detector_rms=rms(fixed[late] - obs),
                standard_rms=rms(standard[late] - obs),
            )
        )
        for i in np.flatnonzero(late):
            rec.append(
                dict(
                    calibration=name,
                    ns=t[i],
                    observed=test[ic, i],
                    block_sem=blocks[ic, i, 5:].std(ddof=1) / np.sqrt(5),
                    predicted=pred[i],
                    standard=standard[i],
                    original=prior[i],
                    fixed=fixed[i],
                    minus_observed=pred[i] - test[ic, i],
                    standard_minus_observed=standard[i] - test[ic, i],
                    finite_minus_standard=pred[i] - standard[i],
                    minus_original=pred[i] - prior[i],
                )
            )
    save(out / "cavity_scores.csv", scores)
    save(out / "cavity_predictions.csv", rec)

    # Interpolate detector coefficients from the two boundary traces, never the center.
    def blind_predictions(freq, name, training=train):
        anchors = (ic - 6, ic + 6)
        coeff = [
            np.linalg.lstsq(basis(t[early], freq[j]), training[j, early], rcond=None)[0]
            for j in anchors
        ]
        outrows = []
        for j in range(ic - 5, ic + 6):
            w = (j - anchors[0]) / 12
            c = (1 - w) * coeff[0] + w * coeff[1]
            ref = basis(t, freq[j]) @ c
            pred = basis(t, freq[j], True) @ c
            for i in np.flatnonzero(late):
                outrows.append(
                    dict(
                        model=name,
                        setting=x[j],
                        ns=t[i],
                        observed=test[j, i],
                        predicted=pred[i],
                        standard=ref[i],
                        minus_observed=pred[i] - test[j, i],
                        standard_minus_observed=ref[i] - test[j, i],
                        finite_minus_standard=pred[i] - ref[i],
                    )
                )
        return outrows

    save(
        out / "blind_corridor.csv",
        blind_predictions(f, "doublet")
        + blind_predictions(quadratic, "quadratic")
        + blind_predictions(four, "four settings"),
    )
    deletions = []
    offsets = np.array([-12, -6, 6, 12])
    for i in range(5):
        retained = (5 * train - blocks[:, :, i]) / 4
        frequencies = observed(t[early], retained[ic + offsets][:, early])[:, 0]
        sq = dict(zip(offsets, frequencies**2, strict=True))
        forecast, _ = four_setting_curve(sq, 6, x, ic)
        records = blind_predictions(forecast, "omit block", retained)
        deletions.append(
            dict(
                omitted_early_block=i + 1,
                center_MHz=forecast[ic],
                turns=forecast[ic] * 0.396,
                central_late_rms=rms(
                    np.array(
                        [r["minus_observed"] for r in records if r["setting"] == x[ic]]
                    )
                ),
                corridor_late_rms=rms(np.array([r["minus_observed"] for r in records])),
            )
        )
    save(out / "four_setting_blocks.csv", deletions)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("build/prepared-exchange"))
    study(p.parse_args().out)
