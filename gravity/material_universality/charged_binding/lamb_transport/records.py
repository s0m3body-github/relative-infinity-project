"""Solar-potential fits to the repeated York settings and held-out frequency differences."""

import csv
from collections import defaultdict
from datetime import UTC, timedelta
from functools import lru_cache
from math import sqrt

from ..hydrogen_continuum.records import ION_HZ
from ..rydberg_transport.response import blind_tests
from ..seasonal_ionization.records import apsidal_span, potential
from .extract import DATA
from .response import gain, local_line_change
from .spectra import installations, reversals

ARCHIVE = "https://doi.org/10.7910/DVN/MJ2RCO"


@lru_cache
def daily_potential():
    from datetime import date

    with (DATA / "earth_sun.csv").open(newline="") as stream:
        return {
            date.fromisoformat(r["utc_date"]): float(potential(r["range_au_at_0ut"]))
            for r in csv.DictReader(stream)
        }


def solar_potential(epoch):
    now = epoch.astimezone(UTC)
    day = now.date()
    fraction = (
        now.hour + now.minute / 60 + (now.second + now.microsecond / 1e6) / 3600
    ) / 24
    u0, u1 = (daily_potential()[day + timedelta(days=i)] for i in (0, 1))
    return u0 + (u1 - u0) * fraction


def fixed_effects(rows, drift=False):
    """Fit one origin per setting with quoted independent frequency errors.

    Rows give setting, signal predictor, frequency, error and a nuisance predictor.
    With drift=True the last column receives a jointly fitted coefficient.
    """
    by_setting = defaultdict(list)
    for setup, x, y, error, t in rows:
        if error <= 0:
            raise ValueError("Frequency uncertainty must be positive")
        by_setting[setup].append((x, y, t, 1 / error**2))
    centered = []
    for group in by_setting.values():
        wsum = sum(w for x, y, t, w in group)
        mx, my, mt = (sum(r[j] * r[3] for r in group) / wsum for j in range(3))
        centered.extend((x - mx, y - my, t - mt, w) for x, y, t, w in group)
    xx = sum(w * x * x for x, y, t, w in centered)
    xy = sum(w * x * y for x, y, t, w in centered)
    if xx <= 0:
        raise ValueError("No potential variation within settings")
    slope, se, nuisance, correlation = xy / xx, 1 / sqrt(xx), 0.0, None
    if drift:
        xt = sum(w * x * t for x, y, t, w in centered)
        tt = sum(w * t * t for x, y, t, w in centered)
        ty = sum(w * t * y for x, y, t, w in centered)
        if tt <= 0 or xx - xt * xt / tt <= 1e-12 * xx:
            raise ValueError("Signal is degenerate with the nuisance variable")
        info = xx - xt * xt / tt
        slope, se = (xy - xt * ty / tt) / info, 1 / sqrt(info)
        nuisance, correlation = (ty - xt * slope) / tt, xt / sqrt(xx * tt)
    chi = sum(w * (y - slope * x - nuisance * t) ** 2 for x, y, t, w in centered)
    return {
        "slope": slope,
        "se": se,
        "chi2": chi,
        "dof": len(rows) - len(by_setting) - 1 - int(drift),
        "nuisance": nuisance,
        "predictor_correlation": correlation,
        "information": 1 / se**2,
    }


def mean_and_variance(values, weights):
    total = sum(weights)
    return sum(v * w for v, w in zip(values, weights, strict=True)) / total, 1 / total


def repeat_scatter(groups):
    scales = {}
    for key, pairs in groups.items():
        weights = [1 / p.fit.error_khz**2 for p in pairs]
        values = [p.fit.offset_khz for p in pairs]
        mean, _ = mean_and_variance(values, weights)
        chi = sum(w * (v - mean) ** 2 for v, w in zip(values, weights, strict=True))
        scales[key] = sqrt(max(1, chi / (len(weights) - 1)))
    return scales


def contrasts(groups, scales, factor):
    changes, covariance = [], [[0.0] * 3 for _ in range(3)]

    def month_mean(pairs, month):
        select = [p for p in pairs if p.first.month == month]
        w = [1 / p.fit.error_khz**2 for p in select]
        f, var = mean_and_variance([p.fit.offset_khz for p in select], w)
        u, _ = mean_and_variance([solar_potential(p.epoch) for p in select], w)
        return f, var, u, len(w)

    for i, (field, month) in enumerate([(8, 6), (18, 5), (18, 7)]):
        key = (4, 3.22, field)
        a, b = (month_mean(groups[key], m) for m in (3, month))
        du, var = b[2] - a[2], a[1] + b[1]
        covariance[i][i] = var
        if i == 2:
            covariance[1][2] = covariance[2][1] = a[1]
        changes.append(
            {
                "field_v_cm": field,
                "early_month": 3,
                "late_month": month,
                "early_pairs": a[3],
                "late_pairs": b[3],
                "early_offset_khz": a[0],
                "late_offset_khz": b[0],
                "observed_khz": b[0] - a[0],
                "se_khz": sqrt(var),
                "repeat_scatter_se_khz": sqrt(var) * scales[key],
                "early_u": a[2],
                "late_u": b[2],
                "delta_u": du,
                "target_khz": float(
                    local_line_change(
                        str(a[2]), str(b[2]), "909871.7", str(0.001 * factor)
                    )
                ),
            }
        )
    return changes, covariance


def contrast_chi2(values, covariance):
    # The 8 V/cm difference is independent. The two 18 V/cm differences share March.
    a, b, d = covariance[1][1], covariance[1][2], covariance[2][2]
    x, y, z = values
    return x * x / covariance[0][0] + (d * y * y - 2 * b * y * z + a * z * z) / (
        a * d - b * b
    )


@lru_cache
def analysis():
    pairs = reversals()
    groups = defaultdict(list)
    for p in pairs:
        groups[p.setup].append(p)
    scales = repeat_scatter(groups)
    factor = float(ION_HZ / 1000 * gain(blind_tests()[1]))
    start = min(p.first for p in pairs)
    visits = installations()

    def rows(pairs, *, adjusted=False, hours=0, power=False, origins="setting"):
        result = []
        for p in pairs:
            x = factor * solar_potential(p.epoch + timedelta(hours=hours))
            days = (p.epoch - start).total_seconds() / 86400
            t = x * (p.setup[2] / 18) ** 2 if power else days
            error = p.fit.error_khz * (scales[p.setup] if adjusted else 1)
            key = p.setup
            if origins == "visit":
                stamp = p.first.strftime("%y%m%d-%H%M%S")
                visit = next(
                    i for i, v in enumerate(visits) if v["first"] <= stamp <= v["last"]
                )
                key = (key, visit)
            if origins == "day":
                key = (key, p.first.date())
            result.append((key, x, p.fit.offset_khz, error, t))
        return result

    fits = {}
    for label, adj in (("formal", False), ("repeat_scatter", True)):
        r = rows(pairs, adjusted=adj)
        fits[label] = fixed_effects(r)
        for origins in ("visit", "day"):
            fits[origins + "_" + label] = fixed_effects(
                rows(pairs, adjusted=adj, origins=origins)
            )
        fits[label + "_time_drift"] = fixed_effects(r, drift=True)
        fits[label + "_field_squared_drift"] = fixed_effects(
            rows(pairs, adjusted=adj, power=True), drift=True
        )
    by_setting = []
    for key, series in groups.items():
        result = fixed_effects(rows(series))
        by_setting.append(
            {
                "setup": key,
                "pairs": len(series),
                "repeat_error_scale": scales[key],
                "information_fraction": result["information"]
                / fits["formal"]["information"],
                "slope": result["slope"],
                "se": result["se"],
            }
        )
    changes, cov = contrasts(groups, scales, factor)
    # March measurements in both fields use the first installation. May and June share the fourth.
    a, b = changes[:2]
    double_y = a["observed_khz"] - b["observed_khz"]
    double_x = (a["delta_u"] - b["delta_u"]) * factor
    double_se = sqrt(cov[0][0] + cov[1][1])
    repeat_se = sqrt(a["repeat_scatter_se_khz"] ** 2 + b["repeat_scatter_se_khz"] ** 2)
    double = {
        "observed_khz": double_y,
        "formal_se_khz": double_se,
        "repeat_se_khz": repeat_se,
        "target_khz": 0.001 * double_x,
        "slope": double_y / double_x,
        "formal_se": double_se / abs(double_x),
        "repeat_se": repeat_se / abs(double_x),
    }
    values = [c["observed_khz"] for c in changes]
    enlarged = [
        [
            v
            * scales[(4, 3.22, changes[i]["field_v_cm"])]
            * scales[(4, 3.22, changes[j]["field_v_cm"])]
            for j, v in enumerate(row)
        ]
        for i, row in enumerate(cov)
    ]
    no_key = {
        str(f): fixed_effects(
            rows([p for p in pairs if p.setup != (4, 3.22, f)], adjusted=True)
        )
        for f in (8, 18)
    }
    dates = sorted({p.first.date() for p in pairs})
    leave_day = [
        fixed_effects(rows([p for p in pairs if p.first.date() != d], adjusted=True))[
            "slope"
        ]
        for d in dates
    ]
    return {
        "gain": float(gain(blind_tests()[1])),
        "apsidal_target_khz": factor * float(apsidal_span()) / 1000,
        "potential_to_khz_per_beta": factor,
        "dates": len(dates),
        "first": str(dates[0]),
        "last": str(dates[-1]),
        "fits": fits,
        "by_setting": by_setting,
        "contrasts": changes,
        "double_difference": double,
        "contrast_covariance_khz2": cov,
        "repeat_contrast_covariance_khz2": enlarged,
        "zero_joint_chi2": contrast_chi2(values, cov),
        "repeat_zero_joint_chi2": contrast_chi2(values, enlarged),
        "target_joint_chi2": contrast_chi2(
            [v - c["target_khz"] for v, c in zip(values, changes, strict=True)], cov
        ),
        "omit_repeated_setting": no_key,
        "leave_date_slope_range": [min(leave_day), max(leave_day)],
        "clock_time_sensitivity": {
            str(h): fixed_effects(rows(pairs, adjusted=True, hours=h))["slope"]
            for h in (-4, 2)
        },
    }


def report():
    from simulator.evidence import Reading, Score, paired_report

    result = analysis()
    changes = result["contrasts"]
    labels = [
        "June minus March, 8 V/cm",
        "May minus March, 18 V/cm",
        "July minus March, 18 V/cm",
    ]
    observed = [
        Reading(text, c["observed_khz"], c["se_khz"])
        for text, c in zip(labels, changes, strict=True)
    ]

    def score(predictions):
        chi = contrast_chi2(
            [a - b.value for a, b in zip(predictions, observed, strict=True)],
            result["contrast_covariance_khz2"],
        )
        return Score(
            predictions,
            chi <= 7.81473,
            {
                "chi2_3df": chi,
                "repeat_scatter_chi2_3df": result["repeat_zero_joint_chi2"],
                "shared_march_variance_khz2": result["contrast_covariance_khz2"][1][2],
            },
        )

    # For constant local strengths a common lapse multiplies the hydrogen gap
    # and the local frequency reference equally. It cancels in each comparison.
    return paired_report(
        "hydrogen-lamb-season",
        ARCHIVE,
        "Three held-out centre differences, joint chi-squared <= 7.815 for 3 df using phase fit errors.",
        "GR local position invariance and stationary atomic parameters",
        "kHz",
        observed,
        score(
            [
                float(
                    local_line_change(
                        str(c["early_u"]), str(c["late_u"]), "909871.7", 0
                    )
                )
                for c in changes
            ]
        ),
        score([0.0] * 3),
        family="GR",
    )


def local_transport():
    """Publish the directly fitted RF-relative line response independently of the radial shape."""
    from fractions import Fraction as F
    from gravity.quantum_exchange.hydrogen_source.atom import H
    from ..constants import ELECTRON_U, EV_PER_U, PROTON_U
    from ..hydrogen_continuum.records import EV_J

    data = analysis()
    nu_khz = 909871.7
    h_ev_s = H / EV_J
    mass_ev = (PROTON_U + ELECTRON_U) * EV_PER_U - ION_HZ * h_ev_s
    convert = data["potential_to_khz_per_beta"]
    full = convert * float(apsidal_span())
    weight = float(F(1000) * h_ev_s / mass_ev) * convert
    result = {}
    for key in (
        "formal",
        "repeat_scatter",
        "repeat_scatter_time_drift",
        "visit_repeat_scatter",
    ):
        fit = data["fits"][key]
        b, e = fit["slope"], fit["se"]
        result[key] = {
            "apsidal_khz": full * b,
            "apsidal_se_khz": full * e,
            "fractional_clock_slope": convert * b / nu_khz,
            "fractional_clock_slope_se": convert * e / nu_khz,
            "excess_weight_over_hydrogen_mass": weight * b,
            "excess_weight_se_over_hydrogen_mass": weight * e,
        }
    return result
