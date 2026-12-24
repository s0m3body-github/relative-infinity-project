"""Cross-binary bounds and transfers with orbit, stellar and Galactic calibrations."""

import csv
import json
from fractions import Fraction as F
from functools import cache
from itertools import product
from math import acos, cos, pi, radians, sqrt
from pathlib import Path

from gravity.compact_binary.j0651 import records as eclipses
from gravity.radiation.hajduch_binary import period_change
from gravity.spherical_collapse.exterior.interval import I
from simulator.comparison import Reading, paired_report
from .. import records as binary
from ..spectra import geometry
from . import response

HERE = Path(__file__).parent
B1913 = "https://doi.org/10.3847/0004-637X/829/1/55"
VLBI = "https://doi.org/10.3847/1538-4357/aacf95"
J1757 = "https://doi.org/10.1093/mnras/stag1861"
ZENODO = "https://doi.org/10.5281/zenodo.54764"


@cache
def archive():
    return json.loads((HERE / "results" / "archive.json").read_text())


@cache
def table(file):
    with (HERE / "results" / file).open() as f:
        reader = csv.reader(f)
        next(reader)
        return tuple(tuple(map(float, row)) for row in reader)


def crossing(days, mass):
    """Round-trip light time across the relative semimajor axis, in seconds."""
    return 2 * (eclipses.T_SUN * mass * (float(days) * binary.DAY / (2 * pi)) ** 2) ** (
        1 / 3
    )


@cache
def frequency_bound():
    band = binary.common_strength()
    jmax, dmin = band["j0348"][1].high, band["j0737"][0].low
    # Cover the full near-circular interval, including zero.
    wj = response.line_weight(2, F(".00001"), F(".00001")).low
    wd = response.line_weight(2, binary.AXES[3], 2 * binary.AXIS_SD[3]).low
    j, d = I(jmax / wj), I(1 - (1 - dmin) / wd)
    overlap = (j * d).sqrt() + ((1 - j) * (1 - d)).sqrt()
    p_j_max = (binary.PDAYS + F(".000000000018")) * binary.DAY
    p_d_min = (binary.AXES[2] - 2 * binary.AXIS_SD[2]) * binary.DAY
    dw = 4 * binary.PI * (1 / p_d_min - 1 / p_j_max)
    span = 2 * (2 * (1 - overlap)).sqrt() / dw
    j_span = (
        2
        * (2 * (1 - j.sqrt())).sqrt()
        * (binary.PDAYS - F(".000000000018"))
        * binary.DAY
        / (4 * binary.PI)
    )
    return dict(
        j_power_max=float(jmax),
        d_power_min=float(dmin),
        j_second_weight=float(wj),
        d_second_weight=float(wd),
        j_upper=float(j.high),
        d_lower=float(d.low),
        delta_angular_frequency_upper=float(dw.high),
        span_seconds_lower=float(span.low),
        j_span_seconds_lower=float(j_span.low),
    )


def source_size(ns_radius_km=30.0):
    if ns_radius_km < 0:
        raise ValueError("A support radius must be nonnegative")
    mlo, mhi, qlo, qhi = 0.166, 0.178, 11.44, 11.96
    a = crossing(binary.PDAYS, mlo * (1 + qlo)) / 2
    mu = mlo * qlo / (1 + qlo)
    wd = sqrt(
        eclipses.T_SUN * mhi * geometry.C / (10 ** (6.035 - 2 * (0.032 + 0.060)) / 100)
    )
    ns = ns_radius_km * 1000 / geometry.C
    eps = (mhi * wd**2 + qhi * mhi * ns**2) / (mu * a**2)
    e = 2e-5
    orbital = 1 - (2 + e) * (2 * e + e**2)
    ecc = (1 + 73 * e**2 / 24 + 37 * e**4 / 96) / (1 - e * e) ** 3.5
    jmax = frequency_bound()["j_power_max"]
    need = mu * a * a * (orbital - sqrt(jmax * ecc))
    return dict(
        power_lower=max(0.0, orbital - eps) ** 2 / ecc,
        max_wd_light_seconds=wd,
        required_wd_light_seconds=sqrt(max(0.0, need - qhi * mhi * ns**2) / mhi),
        required_ns_km=sqrt(max(0.0, need - mhi * wd**2) / (qhi * mhi))
        * geometry.C
        / 1000,
        ns_radius_km=ns_radius_km,
        min_relative_light_seconds=a,
        max_relative_quadrupole=eps,
    )


@cache
def calibration():
    obs = float(binary.chime_band()[1])
    target = obs / binary.material(binary.PDAYS, ".172", "11.70")
    theta = acos(sqrt(target)) / pi
    pj = float(binary.PDAYS) * binary.DAY
    p = float(binary.AXES[2]) * binary.DAY
    band = binary.common_strength()["j0737"]
    lo, hi = float(band[0].low), float(band[1].high)
    for k in range(1000):
        for root in (k - theta, k + theta):
            if root <= 0:
                continue
            t = pj * root / 2
            low, high = response.transmission(str(binary.AXES[3]), p, t)
            if low >= lo and high <= hi:
                return dict(
                    seconds=t,
                    root_index=k,
                    j_target=target,
                    j_prediction=cos(2 * pi * t / pj) ** 2,
                    d_band=[lo, hi],
                    d_prediction=(high + low) / 2,
                    j_circular_power_error=1 - frequency_bound()["j_second_weight"],
                )
            if high >= lo and low <= hi:
                raise ArithmeticError("Ambiguous root at calibration boundary")
    raise ArithmeticError("Neither J0348 root reached the Double Pulsar interval")


def pk_masses(days, e, advance, gamma):
    """Two conservative mass combinations from apsidal timing and Einstein delay."""
    n = 2 * pi / (days * binary.DAY)
    total = (radians(advance) / geometry.YEAR * (1 - e * e) / (3 * n ** (5 / 3))) ** 1.5
    u = gamma * n ** (1 / 3) / (e * total ** (2 / 3))
    companion_fraction = 2 * u / (1 + sqrt(1 + 4 * u))
    return (
        total * (1 - companion_fraction) / eclipses.T_SUN,
        total * companion_fraction / eclipses.T_SUN,
    )


@cache
def orbit(name):
    if name == "b1913":
        header = archive()["parameters"]

        def field(k):
            return float(header[k][0]), float(header[k][-1])

        return tuple(field(k) for k in ("PB", "E", "OMDOT", "GAMMA"))
    if name == "j1757":
        return (
            (0.183537823671, 2e-12),
            (0.605817, 2e-6),
            (10.364986, 8e-6),
            (0.0035931, 0.0000033),
        )
    raise ValueError("Unknown binary")


@cache
def radiation_inputs(name):
    settings = orbit(name)
    (p, dp), (e, de), _, _ = settings
    params = [x for x, s in settings]
    m = pk_masses(*params)

    def rate(days, e, m1, m2):
        a, b = period_change(*(str(x) for x in (days, e, m1, m2)), "1e-24")
        return float((a + b) / 2) * 1e15

    central = rate(p, e, *m)
    # Enclose the rectangular timing errors, including interior extrema, by
    # factoring the symmetric mass product into M^(5/3) z(1-z).
    (k, dk), (g, dg) = settings[2:]
    ps = [p - 2 * dp, p + 2 * dp]
    es = [e - 2 * de, e + 2 * de]
    totals = [
        sum(pk_masses(P, E, K, g))
        for P, E, K in product(ps, es, (k - 2 * dk, k + 2 * dk))
    ]
    # z follows from gamma*n^(1/3)/(e*M^(2/3)); bound each positive input.
    fractions = []
    for P, E, G, M in product(
        ps, es, (g - 2 * dg, g + 2 * dg), (min(totals), max(totals))
    ):
        u = (
            G
            * (2 * pi / (P * binary.DAY)) ** (1 / 3)
            / (E * (M * eclipses.T_SUN) ** (2 / 3))
        )
        fractions.append(2 * u / (1 + sqrt(1 + 4 * u)))
    zlo, zhi = min(fractions), max(fractions)
    zs = (zlo, zhi, min(zhi, max(zlo, 0.5)))
    rates = [
        rate(P, E, M * (1 - z), M * z)
        for P, E, M, z in product(ps, es, (min(totals), max(totals)), zs)
    ]
    if name == "b1913":
        # The paper propagated the full four-parameter covariance; keep the larger independent box as a sensitivity.
        primary = [-2402.63 - 0.1, -2402.63 + 0.1]
    else:
        primary = [min(rates), max(rates)]
    return dict(
        central=central,
        band=primary,
        rectangle=[min(rates), max(rates)],
        masses=m,
        total_band=[min(totals), max(totals)],
    )


def delay_inputs(name, kind):
    (p, dp), *_ = orbit(name)
    masses = radiation_inputs(name)
    if kind == "calibrated":
        return calibration()["seconds"], 0.0
    if kind != "crossing":
        raise ValueError("Unknown source calibration")
    t = crossing(p, sum(masses["masses"]))
    times = [
        crossing(P, M)
        for P, M in product((p - 2 * dp, p + 2 * dp), masses["total_band"])
    ]
    return t, max(t - min(times), max(times) - t)


def kinematic(row, variant, mu):
    d = row[0]
    gal = row[1] + row[2] if variant == 0 else row[variant]
    speed = radians(1 / (3600 * 1000)) / geometry.YEAR
    return (
        gal
        + sum(v * v for v in mu)
        * speed**2
        * d
        * geometry.KPC
        / geometry.C
        * orbit("j1757")[0][0]
        * 86400
        * 1e15
    )


@cache
def sightline():
    gal = table("galaxy.csv")
    nominal = (-4.46, -2.8)
    motion = list(product((-4.46 - 0.08, -4.46 + 0.08), (-2.8 - 1.2, -2.8 + 1.2)))
    offsets = [kinematic(r, v, m) for r in gal for v in (0, 3, 4) for m in motion]
    markers = {}
    for name, d in archive()["dispersion_kpc"].items():
        i = int(d * 20)
        a, b = gal[i : i + 2]
        weight = (d - a[0]) / (b[0] - a[0])
        row = [u + weight * (v - u) for u, v in zip(a, b, strict=True)]
        markers[name] = dict(kpc=d, external_fs=kinematic(row, 0, nominal))
    return dict(range=[min(offsets), max(offsets)], markers=markers)


@cache
def orbit_report(name, kind):
    (p, dp), (e, de), _, _ = orbit(name)
    base = radiation_inputs(name)
    delay, dt = delay_inputs(name, kind)
    args = str(e), p * binary.DAY, delay
    low, high = response.transmission(
        *args, e_error=str(2 * de), period_error=2 * dp * binary.DAY, delay_error=dt
    )
    mid = sum(response.transmission(*args)) / 2
    refband = base["band"]
    if name == "b1913":
        obs, se = -2398.0, 4.0
        correction = 0.0
        external = (0.0, 0.0)
        obsname = "Weisberg & Huang, intrinsic derivative, Eq. 23"
        source = B1913
    else:
        obs, se = -5282.0, 2.0
        obsname = "Singha et al., apparent orbital derivative, Table 2"
        correction = sightline()["markers"]["NE2025"]["external_fs"]
        external = sightline()["range"]
        source = J1757
    measured = (obs - 2 * se, obs + 2 * se)

    def score(factor, band):
        return binary.band_score(
            base["central"] * factor + correction,
            (refband[0] * band[1] + external[0], refband[1] * band[0] + external[1]),
            measured,
        )

    result = paired_report(
        name + "-" + kind + "-delay",
        source,
        (
            "Intersect the two-error corrected timing interval using the covariance-based mass allowance."
            if name == "b1913"
            else "Intersect the two-error apparent timing band over 0–20 kpc, two proper-motion errors, conservative mass uncertainties and the stated Galactic potentials."
        ),
        "Prompt GR quadrupole with the same conservative mass calibration and timing corrections",
        "fs/s orbital period derivative",
        [Reading(obsname, obs, se)],
        score(mid, (low, high)),
        score(1.0, (1.0, 1.0)),
        family="General relativity",
    )
    result.update(
        seconds=delay,
        delay_half_range=dt,
        power=mid,
        power_band=[low, high],
        conservative_inputs=base,
        sources=(
            [source, ZENODO, VLBI]
            if name == "b1913"
            else [
                source,
                "https://arxiv.org/abs/2606.23926",
                "https://doi.org/10.1093/mnras/stw2759",
            ]
        ),
    )
    if name == "b1913":
        # Magnitude |Pdot| = 2.415^{+.003}_{-.009}; signed two-error limits reverse.
        result["vlbi_distance_control"] = dict(
            observed_fs=-2415.0,
            two_error_band=[-2421.0, -2397.0],
            trial_minus_observed=base["central"] * mid + 2415,
            reference_minus_observed=base["central"] + 2415,
            distance_kpc=[4.1, -0.7, 2.0],
            original_ratio=0.9983,
            original_ratio_sd=0.0016,
            vlbi_ratio=[1.005, -0.003, 0.001],
        )
    else:
        result["external_fs"] = sightline()
        result["distance_residuals_fs"] = {
            key: dict(
                trial=base["central"] * mid + v["external_fs"] - obs,
                reference=base["central"] + v["external_fs"] - obs,
            )
            for key, v in sightline()["markers"].items()
        }
        fig = table("figure8.csv")
        # Authors' excess = apparent minus predicted; confidence already contains the timing error.
        result["authors_excess_two_error_envelope_fs"] = [
            min(r[i] - 2 * (r[i] - r[i + 1]) for r in fig for i in (1, 4)),
            max(r[i] + 2 * (r[i + 2] - r[i]) for r in fig for i in (1, 4)),
        ]
    return result


def b1913_crossing():
    return orbit_report("b1913", "crossing")


def b1913_calibrated():
    return orbit_report("b1913", "calibrated")


def j1757_crossing():
    return orbit_report("j1757", "crossing")


def j1757_calibrated():
    return orbit_report("j1757", "calibrated")
