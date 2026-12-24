"""Predict a duration sweep from a separate amplitude sweep on the same silicon spin."""

import csv
from bisect import bisect_left
from math import exp, hypot, lgamma, log, sqrt
from pathlib import Path
from statistics import mean

from simulator.evidence import Reading, Score, paired_report, rms

HERE = Path(__file__).parent
SOURCE = "Undseth et al., Phys. Rev. X 13 041015 (2023), Fig. 3, Zenodo 8233351 v2."


def weights(axis, x):
    if not axis[0] <= x <= axis[-1]:
        raise ValueError("Exposure outside calibration range")
    j = bisect_left(axis, x)
    w = [0.0] * len(axis)
    if x == axis[j]:
        w[j] = 1.0
    else:
        fraction = (x - axis[j - 1]) / (axis[j] - axis[j - 1])
        w[j - 1], w[j] = 1 - fraction, fraction
    return w


def residual_covariance(w, cal_se, obs_se):
    # Shift_i = sum_k w_ik f_k - f_0. Both run-specific zero centres are shared.
    design = [[a - (k == 0) for k, a in enumerate(row)] for row in w]
    return [
        [
            sum(a * b * s * s for a, b, s in zip(u, v, cal_se))
            + obs_se[0] ** 2
            + (obs_se[i + 1] ** 2 if i == j else 0.0)
            for j, v in enumerate(design)
        ]
        for i, u in enumerate(design)
    ]


def whiten(residual, covariance):
    """Forward solve with the Cholesky factor of one spin's covariance."""
    count = len(residual)
    lower = [[0.0] * count for _ in range(count)]
    z = []
    for i in range(count):
        for j in range(i + 1):
            v = covariance[i][j] - sum(lower[i][k] * lower[j][k] for k in range(j))
            lower[i][j] = sqrt(v) if i == j else v / lower[j][j]
        z.append(
            (residual[i] - sum(lower[i][k] * z[k] for k in range(i))) / lower[i][i]
        )
    return z


def chi_log_p(chi, dof):
    """Log survival for an even number of Gaussian degrees of freedom."""
    if dof % 2 or dof < 2:
        raise ValueError("Published duration sweeps have even lengths")
    if chi == 0:
        return 0.0
    z = chi / 2
    terms = [j * log(z) - lgamma(j + 1) for j in range(dof // 2)]
    peak = max(terms)
    return min(0.0, -z + peak + log(sum(exp(v - peak) for v in terms)))


def scan(rows, spin, protocol, center, error):
    seq = [r for r in rows if int(r["spin"]) == spin and r["protocol"] == protocol]
    exposure = [float(r["amplitude_mV"]) ** 2 * float(r["duration_us"]) for r in seq]
    if sorted(set(exposure)) != exposure or exposure[0] != 0:
        raise ValueError("Expected distinct increasing exposure with a zero reading")
    zero = float(seq[0][center])
    return (
        seq,
        exposure,
        [1000 * (float(r[center]) - zero) for r in seq],
        [1000 * float(r[error]) for r in seq],
    )


def evaluate_lines(rows, gaussian=False):
    readings, predictions, peak_predictions = [], [], []
    by_spin = {}
    center, error = (
        ("gaussian_MHz", "gaussian_se_MHz") if gaussian else ("center_MHz", "se_MHz")
    )
    for spin in range(1, 7):
        cal, energy, shift, se = scan(rows, spin, "amplitude", center, error)
        obs, held, y, obs_se = scan(rows, spin, "duration", center, error)
        w = [weights(energy, e) for e in held[1:]]
        pred = [sum(a * b for a, b in zip(row, shift)) for row in w]
        peak = shift[
            next(i for i, r in enumerate(cal) if float(r["amplitude_mV"]) == 200.0)
        ]
        signed = [a - b for a, b in zip(pred, y[1:])]
        cov = residual_covariance(w, se, obs_se)
        z = whiten(signed, cov)
        chi = sum(a * a for a in z)
        unit = whiten([1.0] * len(z), cov)
        offset = sum(a * b for a, b in zip(unit, z)) / sum(a * a for a in unit)
        by_spin[f"Q{spin}"] = {
            "n": len(z),
            "rms_kHz": rms(signed),
            "mean_signed_kHz": mean(signed),
            "zero_rms_kHz": rms(y[1:]),
            "peak_only_rms_kHz": rms(peak - a for a in y[1:]),
            "chi_square": chi,
            "log_p": chi_log_p(chi, len(z)),
            "amplitude_zero_se_kHz": se[0],
            "duration_zero_se_kHz": obs_se[0],
            "common_residual_offset_kHz": offset,
            "chi_square_after_fitting_offset": sum(
                (a - offset * b) ** 2 for a, b in zip(z, unit)
            ),
            "endpoint_observed_kHz": y[-1],
            "endpoint_predicted_kHz": pred[-1],
        }
        predictions.extend(pred)
        peak_predictions.extend([peak] * len(z))
        readings.extend(
            Reading(
                f"Q{spin}, {float(r['duration_us']):.6g} us", a, hypot(b, obs_se[0])
            )
            for r, a, b in zip(obs[1:], y[1:], obs_se[1:])
        )
    chi = sum(r["chi_square"] for r in by_spin.values())
    ln_p = chi_log_p(chi, len(readings))
    metrics = {
        "rms_kHz": rms(a - r.value for a, r in zip(predictions, readings)),
        "zero_rms_kHz": rms(r.value for r in readings),
        "peak_only_rms_kHz": rms(
            a - r.value for a, r in zip(peak_predictions, readings)
        ),
        "chi_square": chi,
        "dof": len(readings),
        "log_p": ln_p,
        "spins_beating_zero": sum(
            r["rms_kHz"] < r["zero_rms_kHz"] for r in by_spin.values()
        ),
        "spins_beating_peak_only": sum(
            r["rms_kHz"] < r["peak_only_rms_kHz"] for r in by_spin.values()
        ),
    }
    return readings, Score(predictions, ln_p >= log(0.05), metrics), by_spin


def published_selection(rows, gaussian=False):
    """Recreate the notebook's common frequency origin and displayed points."""
    cf, ef = (
        ("gaussian_MHz", "gaussian_se_MHz") if gaussian else ("center_MHz", "se_MHz")
    )
    all_errors, clean_errors, zero_errors, peak_errors, interpolation_errors = (
        [],
        [],
        [],
        [],
        [],
    )
    chi, clean_chi = 0.0, 0.0
    by_spin = {}
    for q in range(1, 7):
        cal = [r for r in rows if int(r["spin"]) == q and r["protocol"] == "amplitude"]
        obs = [r for r in rows if int(r["spin"]) == q and r["protocol"] == "duration"]
        # Undseth's notebook omits the amplitude origin for Q4 and these duration settings.
        use = [
            j
            for j in range(1, len(obs))
            if not ((q == 4 and j == 14) or (q == 6 and j >= 20))
        ]
        plotted_cal = cal[1:] if q == 4 else cal
        axis = [float(r["amplitude_mV"]) ** 2 * 2 for r in plotted_cal]
        w = [weights(axis, 200**2 * float(obs[j]["duration_us"])) for j in use]
        se = [1000 * float(r[ef]) for r in plotted_cal]
        obs_se = [1000 * float(obs[j][ef]) for j in use]
        # On the displayed convention the common duration zero cancels exactly.
        delta = [
            sum(
                a * 1000 * (float(r[cf]) - float(obs[j][cf]))
                for a, r in zip(v, plotted_cal)
            )
            for v, j in zip(w, use)
        ]
        cov = [
            [
                sum(a * b * s * s for a, b, s in zip(u, v, se))
                + (obs_se[i] ** 2 if i == j else 0.0)
                for j, v in enumerate(w)
            ]
            for i, u in enumerate(w)
        ]
        stat = sum(z * z for z in whiten(delta, cov))
        chi += stat
        all_errors.extend(delta)
        zero_offset = 1000 * (float(cal[0][cf]) - float(obs[0][cf]))
        by_spin[f"Q{q}"] = {
            "n": len(use),
            "rms_kHz": rms(delta),
            "mean_signed_kHz": mean(delta),
            "chi_square": stat,
            "amplitude_minus_duration_zero_kHz": zero_offset,
        }
        duration_energy = 200**2 * float(obs[-1]["duration_us"])
        if axis[-1] != duration_energy:
            raise ValueError(
                "The two endpoint pulses must have exactly equal nominal exposure"
            )
        endpoint = 1000 * (float(cal[-1][cf]) - float(obs[-1][cf]))
        endpoint_se = 1000 * hypot(float(cal[-1][ef]), float(obs[-1][ef]))
        by_spin[f"Q{q}"]["equal_exposure_endpoint"] = {
            "in_published_plot": len(obs) - 1 in use,
            "centre_difference_kHz": endpoint,
            "centre_se_kHz": endpoint_se,
            "shift_difference_own_zeros_kHz": endpoint - zero_offset,
            "shift_se_kHz": hypot(
                endpoint_se, 1000 * float(cal[0][ef]), 1000 * float(obs[0][ef])
            ),
        }
        peak = next(r for r in cal if float(r["amplitude_mV"]) == 200.0)
        zero_errors.extend(1000 * (float(obs[0][cf]) - float(obs[j][cf])) for j in use)
        peak_errors.extend(1000 * (float(peak[cf]) - float(obs[j][cf])) for j in use)
        loo = []
        for i in range(1, len(axis) - 1):
            if axis[i] < 200**2 * float(obs[use[0]]["duration_us"]) or axis[
                i
            ] > 200**2 * float(obs[use[-1]]["duration_us"]):
                continue
            u = weights([axis[i - 1], axis[i + 1]], axis[i])
            loo.append(
                1000
                * sum(
                    a * (float(plotted_cal[k][cf]) - float(plotted_cal[i][cf]))
                    for a, k in zip(u, (i - 1, i + 1))
                )
            )
        interpolation_errors.extend(loo)
        by_spin[f"Q{q}"]["amplitude_leave_one_out_rms_kHz"] = rms(loo)
        if q != 4:
            shifted = [v - zero_offset for v in delta]
            shifted_cov = residual_covariance(
                w, se, [1000 * float(obs[0][ef]), *obs_se]
            )
            clean_chi += sum(z * z for z in whiten(shifted, shifted_cov))
            clean_errors.extend(shifted)
    return {
        "n": len(all_errors),
        "rms_kHz": rms(all_errors),
        "chi_square": chi,
        "by_spin": by_spin,
        "zero_rms_kHz": rms(zero_errors),
        "peak_only_rms_kHz": rms(peak_errors),
        "amplitude_leave_one_out_rms_kHz": rms(interpolation_errors),
        "separate_zeros_five_spins": {
            "n": len(clean_errors),
            "rms_kHz": rms(clean_errors),
            "chi_square": clean_chi,
        },
    }


def measured(directory=HERE / "data"):
    with (directory / "centers.csv").open() as f:
        rows = list(csv.DictReader(f))
    readings, score, spins = evaluate_lines(rows)
    out = paired_report(
        "spin-pulse-exposure",
        SOURCE,
        "Predict the withheld duration sweeps within their joint 95% measurement region.",
        "Matched spectroscopy with a response to programmed pulse exposure",
        "kHz",
        readings,
        score,
        score,
        family="Spin thermometry",
    )
    out["by_spin"] = spins
    _, alt, groups = evaluate_lines(rows, True)
    out["gaussian_line_sensitivity"] = {"metrics": alt.metrics, "by_spin": groups}
    out["published_selection"] = published_selection(rows)
    out["gaussian_published_selection"] = published_selection(rows, True)
    return out
