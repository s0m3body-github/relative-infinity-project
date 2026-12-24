"""Twelve signed Keck velocity contrasts with the velocity zero removed for each star."""

import csv
from math import fsum, pi, radians, sin
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report
from . import clocks, shutter

SOURCE = "https://arxiv.org/pdf/1907.11291#page=26"


def measurements():
    with Path(__file__).with_name("velocities.csv").open(newline="") as stream:
        return [
            dict(star=r["star"], bin=int(r["bin"]), **{k: float(r[k]) for k in ("low", "velocity", "high")})
            for r in csv.DictReader(stream)
        ]


def contrasts(points):
    """Half the difference across half a cycle. Propagate both asymmetric endpoints once."""
    if len(points) != 12 or [r["bin"] for r in points] != list(range(12)):
        raise ValueError("Expected a complete ordered cycle of twelve phase bins.")
    return [
        dict(
            bin=a["bin"],
            observed=(a["velocity"] - b["velocity"]) / 2,
            low=(a["low"] - b["high"]) / 2,
            high=(a["high"] - b["low"]) / 2,
        )
        for a, b in zip(points[:6], points[6:], strict=True)
    ]


def velocities(power, q=float(clocks.Q), inclination=84.146, loss=float(clocks.hot.LOSS)):
    speed = (5 * loss * (1 + q) ** 2 / (192 * pi * q * power)) ** 0.2
    k2 = speed * clocks.hot.C / 1000 * sin(radians(inclination)) / (1 + q)
    return q * k2, k2


def line_amplitudes(power, smear=1 / 1.2, correction=0.68):
    k1, k2 = velocities(power)
    return k1 * smear, k2 * smear * (1 - correction * float(clocks.R2) * (1 + float(clocks.Q)))


def velocity_bounds(passive):
    """Two-marginal-error and tidal envelope for the independent centre-of-mass velocities."""
    qlo, qhi = 0.333, 0.481
    floor = clocks.passive_power(clocks.impedance.delayed_share(1, qlo))[0] if passive else 1.0
    error = 2 * clocks.hot.DLOSS + clocks.hot.EXTERNAL
    slow = dict(power=1.0, inclination=84.146 - 2 * 0.570, loss=float((clocks.hot.LOSS - error) * 0.9))
    fast = dict(power=float(floor), inclination=84.146 + 2 * 0.654, loss=float(clocks.hot.LOSS + error))
    # K1 increases and K2 decreases with q when power is held constant.
    return [
        [velocities(q=qlo, **slow)[0], velocities(q=qhi, **fast)[0]],
        [velocities(q=qhi, **slow)[1], velocities(q=qlo, **fast)[1]],
    ]


def interval_units(value, measurement):
    delta = value - measurement["observed"]
    width = (
        measurement["high"] - measurement["observed"]
        if delta >= 0
        else measurement["observed"] - measurement["low"]
    )
    return delta / width


def report():
    data = measurements()
    pairs = [
        dict(star=star, **r)
        for star in ("primary", "secondary")
        for r in contrasts([v for v in data if v["star"] == star])
    ]
    trials = clocks.gravity()["central_comparisons"]

    def score(power, smear=1 / 1.2, correction=0.68):
        a, b = line_amplitudes(power, smear, correction)
        predictions = [(-a if r["star"] == "primary" else b) * sin(2 * pi * r["bin"] / 12) for r in pairs]
        pulls = [interval_units(y, r) for r, y in zip(pairs, predictions, strict=True)]
        return Score(predictions, max(map(abs, pulls)) <= 2, {"max_abs_interval_units": max(map(abs, pulls))})

    power = trials["junction_rms"]["power"]
    result = paired_report(
        "j1539-keck-line-velocities",
        SOURCE,
        "At the central eclipse shape and decay, each of twelve half-orbit differences must lie within twice its two asymmetric propagated plotted widths. Apply a 1.20 smearing correction and the central irradiated-face correction.",
        "Prompt GR quadrupole with the same eclipse inputs, coadds and line-formation correction",
        "km/s",
        [
            Reading(f"{r['star']} bins {r['bin']} minus {r['bin']+6}, divided by two", r["observed"])
            for r in pairs
        ],
        score(power),
        score(1.0),
        family="Binary spectroscopy",
    )
    for p, r in zip(result["comparison"]["points"], pairs, strict=True):
        p.update(
            observed_lower=r["low"],
            observed_upper=r["high"],
            acceptance_lower=2 * r["low"] - r["observed"],
            acceptance_upper=2 * r["high"] - r["observed"],
        )
    result["input_velocities"] = data
    result["material_centre_of_mass_km_s"] = velocities(power)
    result["reference_centre_of_mass_km_s"] = velocities(1.0)
    result["centre_of_mass_enclosures_km_s"] = {
        "finite": velocity_bounds(True),
        "standard": velocity_bounds(False),
    }
    result["line_amplitudes_km_s"] = {"finite": line_amplitudes(power), "standard": line_amplitudes(1.0)}
    result["calibration"] = dict(
        q=float(clocks.Q),
        r1=float(clocks.R1),
        r2=float(clocks.R2),
        inclination_deg=84.146,
        orbital_period_s=float(clocks.hot.P),
        period_loss=float(clocks.hot.LOSS),
        exposure_s=52.0,
        coadd_orbit_fraction=1 / 3,
        brightness_correction=0.68,
        brightness_correction_se=0.04,
        smearing_gain=1.20,
        fit_exposures_reported=317,
    )
    result["reported_corrected_velocities_km_s"] = [[292, -283, 254], [961, -139, 178]]
    result["earlier_half_kelvin"] = dict(
        predictions=score(trials["half_kelvin"]["power"]).predictions,
        **score(trials["half_kelvin"]["power"]).metrics,
    )
    result["optics_sensitivity"] = [
        dict(
            throughput=e,
            brightness_correction=c,
            finite=score(power, e, c).metrics,
            reference=score(1.0, e, c).metrics,
        )
        for e in (0.80, 1 / 1.2)
        for c in (0.60, 0.76)
    ]
    result["shutter_audit"] = shutter.audit()
    result["archive_window_scores"] = []
    for window in result["shutter_audit"]["models"]:
        reading = dict(ephemeris=window["ephemeris"], window=window["window"])
        for label, transfer in (("finite", power), ("standard", 1.0)):
            primary, secondary = line_amplitudes(transfer, smear=1.0)
            reading[label] = max(
                abs(interval_units(s * amplitude, row))
                for row in pairs
                for amplitude in [(-primary if row["star"] == "primary" else secondary)]
                for s in window["pairs"][row["bin"]]["sine_range"]
            )
        result["archive_window_scores"].append(reading)
    result["first_harmonic_km_s"] = {}
    for star, sgn in (("primary", -1), ("secondary", 1)):
        pts = [r for r in data if r["star"] == star]
        weights = [sgn * sin(2 * pi * r["bin"] / 12) / 6 for r in pts]
        estimate = fsum(w * r["velocity"] for w, r in zip(weights, pts))
        lo = fsum(min(w * r["low"], w * r["high"]) for w, r in zip(weights, pts))
        hi = fsum(max(w * r["low"], w * r["high"]) for w, r in zip(weights, pts))
        result["first_harmonic_km_s"][star] = [lo, estimate, hi]
    return result
