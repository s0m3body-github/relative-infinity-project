"""Published spectroscopic differences, precision with a free origin, and apparatus controls."""

import csv
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import ceil, hypot, sqrt
from pathlib import Path
from statistics import mean, stdev

from clocks.solar_potential.hajduch_yb_solar import MASS_AU, read as read_solar
from gravity.quantum_exchange.hydrogen_source.atom import (
    ALPHA,
    C,
    H,
    HBAR,
    MP_OVER_ME,
    reduced_mass,
)
from gravity.material_universality.charged_binding.hydrogen_height import (
    records as optical,
)
from ..hydrogen_continuum.records import ION_HZ, NU16
from ..rydberg_transport.response import upper_weights
from .response import (
    circular_energy,
    circular_local_interval,
    clock_ratio,
    field_weights,
    parabolic_state,
    two_level_limit,
)

DATA = Path(__file__).with_name("data")
ETH = "https://doi.org/10.1103/PhysRevLett.132.113001"
MIT = "https://hdl.handle.net/1721.1/8292"
HFS_SOURCE = "https://doi.org/10.1103/PhysRevLett.130.203001"
STARK_SOURCE = "https://doi.org/10.1103/PhysRevA.108.042803"
HF_KHZ = F("177556.83887")
PUBLISHED_LIMIT_KHZ = F("822025399526.6")
MIT_RINF_KHZ = 3_289_841_960_306
# The mass ratio applied to the MIT reduction itself, Table 8.3.
MIT_MASS_FACTOR = F("1.0005446170232")


def rows(filename):
    with (DATA / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))


def potential(radius_au):
    return MASS_AU * (1 - 1 / F(radius_au))


def apsidal_span():
    radii = {r["role"]: r["range_au"] for r in read_solar("earth_sun")}
    return potential(radii["aphelion"]) - potential(radii["perihelion"])


def scan_stats(y, errors):
    mu, sigma = optical.estimate(y, errors)
    chi = sum(((v - mu) / e) ** 2 for v, e in zip(y, errors, strict=True))
    return {
        "count": len(y),
        "weighted_khz": mu,
        "formal_se_khz": sigma,
        "reduced_chi2": chi / (len(y) - 1),
        "mean_khz": mean(y),
        "sample_sd_khz": stdev(y),
    }


@lru_cache(maxsize=1)
def scan_analysis():
    data = rows("zurich_scans.csv")

    def summary(group):
        return scan_stats(
            [float(r["offset_khz"]) for r in group],
            [float(r["bar_khz"]) for r in group],
        )

    groups = []
    for n, f in [(20, 0), (20, 1), (24, 1)]:
        g = [r for r in data if (int(r["upper_n"]), int(r["initial_f"])) == (n, f)]
        groups.append({"upper_n": n, "initial_f": f, **summary(g)})
    combined = summary(data)
    span = float(apsidal_span())
    # A shift of the ground separation with fixed optical gaps has unit absolute
    # transfer to the measured 2S threshold. Its fractional shift refers to I_1.
    lever = float(ION_HZ / 1000) * span
    empirical_se = 2.4  # Published dispersion contribution for all 525 scans
    target_khz = lever * 0.001
    return {
        "dated_threshold_scans": 0,
        "groups": groups,
        "combined": combined,
        "apsidal_span": span,
        "target_apsidal_khz": target_khz,
        "formal_beta_floor": 2 * combined["formal_se_khz"] / lever,
        "dispersion_beta_floor": 2 * empirical_se / lever,
        "excited_fractional_beta_floor": 2
        * empirical_se
        / (float(PUBLISHED_LIMIT_KHZ) * span),
        "ideal_counts_at_1sigma": ceil(
            len(data) * (2 * empirical_se / target_khz) ** 2
        ),
        "ideal_counts_at_1_96sigma": ceil(
            len(data) * (1.96 * 2 * empirical_se / target_khz) ** 2
        ),
    }


def two_point_fit(delta, errors, start_u, end_u):
    scale = float(MIT_RINF_KHZ * (end_u - start_u))
    return {
        "change_khz": delta,
        "se_khz": errors,
        "beta": delta / scale,
        "beta_se": errors / scale,
    }


@lru_cache(maxsize=1)
def circular_analysis():
    data = rows("mit_circular.csv")
    values = {int(r["set_id"]): int(r["cRinf_minus_3289841960000_khz"]) for r in data}
    errors = {int(r["set_id"]): int(r["se_khz"]) for r in data}
    dates = sorted({r["local_date"] for r in data})
    ranges = {
        r["local_date"]: {k: potential(r[k]) for k in ("start_au", "noon_au", "end_au")}
        for r in rows("earth_sun.csv")
    }
    u = [ranges[d]["noon_au"] for d in dates]
    changes = [values[4] - values[1], values[5] - values[2]]
    se = [hypot(errors[4], errors[1]), hypot(errors[5], errors[2])]
    even = two_point_fit(mean(changes), hypot(*se) / 2, u[0], u[2])
    window = [
        float(MIT_RINF_KHZ * (ranges[dates[2]][end] - ranges[dates[0]][start]))
        for start, end in product(("start_au", "end_au"), repeat=2)
    ]

    def pool(subset):
        s = scan_stats([values[i] for i in subset], [errors[i] for i in subset])
        return {
            "mean_offset_khz": s["weighted_khz"],
            "formal_se_khz": s["formal_se_khz"],
            "reduced_chi2": s["reduced_chi2"],
        }

    low = [int(r["set_id"]) for r in data if r["low_density"] == "1"]
    # At equal +0.2 V on the two dates use a separate same-day +0.5 V
    # low-minus-high density contrast, assuming a transferable class offset.
    corrected = (values[3] - values[1]) - (values[6] - values[4])
    return {
        "records": len(data),
        "dates": dates,
        "u_span": float(u[-1] - u[0]),
        "high_density_n27_span": float(u[2] - u[0]),
        "centred_potentials": [float(x) for x in u],
        "polarity_changes_khz": changes,
        "polarity_se_khz": se,
        "even_change_khz": even["change_khz"],
        "even_se_khz": even["se_khz"],
        "even_beta": even["beta"],
        "even_beta_se": even["beta_se"],
        "beta_over_local_day": sorted(even["change_khz"] / x for x in window),
        "se_over_local_day": sorted(even["se_khz"] / x for x in window),
        "low_positive": two_point_fit(
            values[6] - values[3], hypot(errors[6], errors[3]), u[1], u[2]
        ),
        "density_corrected_same_positive_bias": two_point_fit(
            corrected, hypot(*(errors[i] for i in (3, 1, 6, 4))), u[0], u[1]
        ),
        "low_density_same_day_minus_plus_khz": values[7] - values[6],
        "low_density_same_day_se_khz": hypot(errors[7], errors[6]),
        "low_density": pool(low),
        "high_density": pool([i for i in values if i not in low]),
        "combined": pool(list(values)),
        "published_low_density_stat_khz": 33,
        "published_dipole_systematic_khz": 36,
        "published_total_uncertainty_khz": 69,
    }


@lru_cache(maxsize=1)
def series_analysis():
    centres = rows("bohr_centres.csv")
    f0, f1, f24 = [F(r["frequency_khz"]) for r in centres]
    s0, s1, s24 = [float(r["dispersion_mean_khz"]) for r in centres]
    a, b = upper_weights(20, 24)
    rydberg = MIT_RINF_KHZ / MIT_MASS_FACTOR
    spacing = F(1, 400) - F(1, 576)
    observations = [float(f0 - f1), float(f24 - f1)]
    predictions = [float(HF_KHZ), float(rydberg * spacing)]
    # Both differences subtract the same n=20, F=1 centre.
    # Treat the common-mode Stark/Doppler and absolute corrections as shared
    # for the nominal test. Only independent external calibration variance is added.
    mass_se = F("0.0000000000012")
    ruler_se = hypot(
        float(69 * spacing / MIT_MASS_FACTOR),
        float(rydberg * spacing * mass_se / MIT_MASS_FACTOR),
    )
    covariance = [
        [s0**2 + s1**2 + 0.00085**2, s1**2],
        [s1**2, s1**2 + s24**2 + ruler_se**2],
    ]
    residuals = [x - y for x, y in zip(predictions, observations, strict=True)]
    v, c, z = covariance[0][0], covariance[0][1], covariance[1][1]
    x, y = residuals
    chi = (z * x * x - 2 * c * x * y + v * y * y) / (v * z - c * c)
    abs_se = [hypot(float(r["stat_khz"]), float(r["syst_prl_khz"])) for r in centres]
    limit = two_level_limit(f1, f24)
    return {
        "observed_khz": observations,
        "predicted_khz": predictions,
        "signed_residuals_khz": residuals,
        "covariance_khz2": covariance,
        "joint_chi2": chi,
        "independent_absolute_difference_se_khz": [
            hypot(abs_se[0], abs_se[1], 0.00085),
            hypot(abs_se[1], abs_se[2], ruler_se),
        ],
        "external_spacing_se_khz": ruler_se,
        "two_level_limit_khz": float(limit),
        "two_level_minus_published_khz": float(limit - PUBLISHED_LIMIT_KHZ),
        "two_level_dispersion_se_khz": hypot(float(a) * s1, float(b) * s24),
        "two_level_independent_absolute_se_khz": hypot(
            float(a) * abs_se[1], float(b) * abs_se[2]
        ),
        "two_level_beta_floor": 2
        * hypot(float(a) * s1, float(b) * s24)
        / float(ION_HZ / 1000 * apsidal_span()),
    }


def clock_transfer():
    nu12 = F(optical.NU12)
    nu26 = NU16 - nu12
    ion = nu12 + 1000 * (PUBLISHED_LIMIT_KHZ + HF_KHZ / 4)
    ratio = clock_ratio(nu12, nu26, 1000 * PUBLISHED_LIMIT_KHZ, 1000 * HF_KHZ)
    independent = optical.analysis()
    se12, se26 = (independent[key]["slope_se"] for key in ("optical", "six_p"))
    c12, c26 = nu12 / ion - nu12 / NU16, -nu26 / NU16
    return {
        "ratio_to_1s6p": float(ratio),
        "ratio_to_1s2s": float(ion / nu12),
        "clock_weight_12": float(c12),
        "clock_weight_26": float(c26),
        "earlier_optical_beta_se_on_1s6p": hypot(float(c12) * se12, float(c26) * se26),
        "earlier_optical_beta_se_on_1s2s": abs(float(nu12 / ion - 1)) * se12,
        "centroid_anchor_difference_hz": float(ion - ION_HZ),
    }


def field_analysis():
    fields = rows("stark_fields.csv")
    peaks = rows("stark_peaks.csv")
    samples = rows("stark_spectra.csv")
    strengths = [F(r["fit_v_cm"]) for r in fields]
    branches = [
        [F(r["midpoint_mhz"]) for r in peaks if int(r["k"]) == k] for k in (-2, 0, 2)
    ]
    slopes = [
        [(y[i + 1] - y[i]) / (strengths[i + 1] - strengths[i]) for i in range(3)]
        for y in branches
    ]
    outer = [
        (y[-1] - y[0]) / (strengths[-1] - strengths[0])
        for y in (branches[0], branches[2])
    ]
    weights = [field_weights(m, p) for m, p in zip(slopes[0], slopes[2], strict=True)]
    deltas = [int(r["center_khz"]) - int(fields[0]["center_khz"]) for r in fields[1:]]
    errors = [int(r["center_fit_se_khz"]) for r in fields]
    cov = [
        [errors[0] ** 2 + (s * s if i == j else 0) for j in range(len(deltas))]
        for i, s in enumerate(errors[1:])
    ]
    return {
        "sample_counts": [
            sum(r["nominal_v_cm"] == s["nominal_v_cm"] for r in samples) for s in fields
        ],
        "minus_slope_mhz_per_v_cm": float(outer[0]),
        "plus_slope_mhz_per_v_cm": float(outer[1]),
        "adjacent_branch_secants": [list(map(float, s)) for s in slopes],
        "minus_weights": [float(w[0]) for w in weights],
        "blinded_changes_khz": deltas,
        "covariance_khz2": cov,
        "shared_anchor_variance_khz2": errors[0] ** 2,
    }


def field_report():
    from simulator.evidence import Reading, Score, paired_report

    d = field_analysis()
    observed = [
        Reading(
            f"{f} minus 0.4 V/cm, corrected centre", x, sqrt(d["covariance_khz2"][i][i])
        )
        for i, (f, x) in enumerate(
            zip((0.8, 1.2, 1.6), d["blinded_changes_khz"], strict=True)
        )
    ]
    # Dipole from the finite orbital; the reported optical centres have the
    # experimental higher Stark terms (including the lower-state shift) removed.
    _, dipole = parabolic_state(20, 0, 1)
    a_mu = HBAR / (reduced_mass(MP_OVER_ME) * C * ALPHA)
    khz_per_v_cm = 100 * F("1.602176634e-19") * a_mu / (1000 * H)
    fields = [F(r["fit_v_cm"]) for r in rows("stark_fields.csv")]
    h = [float((f - fields[0]) * 30 * dipole * khz_per_v_cm) for f in fields[1:]]

    def compare(values):
        pull = max(
            abs(v - r.value) / r.standard_error
            for v, r in zip(values, observed, strict=True)
        )
        return Score(
            values,
            pull <= 1.96,
            {
                "max_abs_pull": pull,
                "shared_anchor_variance_khz2": d["shared_anchor_variance_khz2"],
            },
        )

    return paired_report(
        "hydrogen-rydberg-stark-centres",
        STARK_SOURCE,
        "Three held-out corrected centres within 1.96 combined fit errors of the low-field centre.",
        "Hydrogen Stark spectroscopy with the experimental field and line-shape correction",
        "kHz",
        observed,
        compare(h),
        compare([0.0] * 3),
        family="Atomic physics",
    )


def series_report():
    from simulator.evidence import Reading, Score, paired_report

    d = series_analysis()
    hspacing = (
        2 * (circular_energy(24) - circular_energy(20)) * MIT_RINF_KHZ / MIT_MASS_FACTOR
    )
    observed = [
        Reading(label, val, sqrt(d["covariance_khz2"][i][i]))
        for i, (label, val) in enumerate(
            zip(("2S hyperfine", "n=24 minus n=20"), d["observed_khz"], strict=True)
        )
    ]

    def compare(predicted):
        pulls = [
            (p - r.value) / r.standard_error
            for p, r in zip(predicted, observed, strict=True)
        ]
        return Score(
            predicted,
            max(map(abs, pulls)) <= 1.96,
            {
                "max_abs_pull": max(map(abs, pulls)),
                "shared_variance_khz2": d["covariance_khz2"][0][1],
                "joint_chi2_two_dof": d["joint_chi2"],
            },
        )

    return paired_report(
        "hydrogen-rydberg-series-spacing",
        f"{ETH} ; {MIT} ; {HFS_SOURCE}",
        "Both optical differences within 1.96 dispersion and calibration errors with shared shifts.",
        "Coulomb Bohr spacings and measured 2S hyperfine interval",
        "kHz",
        observed,
        compare([float(HF_KHZ), float(hspacing)]),
        compare(d["predicted_khz"]),
        family="Atomic physics",
    )


def circular_report():
    from simulator.evidence import Reading, Score, paired_report

    d = circular_analysis()
    r = {row["local_date"]: potential(row["noon_au"]) for row in rows("earth_sun.csv")}
    early, late = (1 + r[day] for day in ("2000-04-12", "2000-05-16"))
    h = float(
        MIT_RINF_KHZ
        * (circular_local_interval(27, late) / circular_local_interval(27, early) - 1)
    )
    observed = [
        Reading(f"May 16 minus April 12, {sign} bias", y, e)
        for sign, y, e in zip(
            ("+", "−"), d["polarity_changes_khz"], d["polarity_se_khz"], strict=True
        )
    ]

    def compare(prediction):
        pull = max(abs(prediction - r.value) / r.standard_error for r in observed)
        return Score(
            [prediction] * 2,
            pull <= 1.96,
            {
                "max_abs_pull": pull,
                "even_change_khz": d["even_change_khz"],
                "even_se_khz": d["even_se_khz"],
                "se_solar_coefficient": d["even_beta_se"],
            },
        )

    return paired_report(
        "hydrogen-circular-ramsey-dates",
        MIT,
        "Both n=27 changes within 1.96 quoted fit errors under stable field and density corrections.",
        "GR local position invariance and hydrogen circular levels",
        "kHz on cR∞ scale",
        observed,
        compare(h),
        compare(0.0),
        family="GR",
    )
