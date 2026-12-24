"""Public shock-tube cross sections and two independent quiet-Sun spectral scans."""

import csv
from collections import defaultdict
from fractions import Fraction as F
from functools import lru_cache
from itertools import pairwise
from math import sqrt
from pathlib import Path
from statistics import mean

from gravity.quantum_exchange.hydrogen_source.atom import C, H
from gravity.static_fields.finite_gravity import rational

from ..constants import ELECTRON_U, EV_PER_U, PROTON_U
from ..hydrogen_height.records import HYPERFINE_1S_HZ, IONIZATION_F0_HZ, NU12
from ..rydberg_transport.response import blind_tests
from .atomic import cross_section, stobbe
from .transport import coulomb_gaps, energy_bracket, potential, secant

DATA = Path(__file__).parent / "data"
ION_HZ = IONIZATION_F0_HZ - 3 * HYPERFINE_1S_HZ / 4
NU16 = NU12 + 730_690_248_610_790
LAB_EDGE = C * 10**10 / ION_HZ
LAB_RATIO = ION_HZ / NU16
EV_J = F("1.602176634e-19")
BLUE = F("909.5")
# Sensitivity allowance spanning the two terrestrial 2S–6P carrier assignments.
REF_ALLOWANCE_HZ = 10**9
N24_FROM_2S_F1 = F("816316977250.3") * 1000


def rows(filename):
    with (DATA / filename).open(newline="") as stream:
        return list(csv.DictReader(stream))


@lru_cache(maxsize=1)
def profiles():
    spectra = defaultdict(list)
    for row in rows("spectra.csv"):
        spectra[row["profile"]].append((float(row["wavelength_A"]), float(row["radiance_native"])))
    return spectra


def band(samples, lo, hi):
    return [y for x, y in samples if lo <= x <= hi]


def line_centroid(samples, lo, hi):
    """Trapezoid first moment above a linear endpoint background, on a complete window."""
    selected = [(x, y) for x, y in samples if lo <= x <= hi]
    (x0, y0), (x1, y1) = selected[0], selected[-1]
    sub = [(x, y - y0 - (x - x0) * (y1 - y0) / (x1 - x0)) for x, y in selected]
    area = moment = 0
    for (x, y), (xx, yy) in pairwise(sub):
        area += (xx - x) * (yy + y) / 2
        moment += (xx - x) * (x * y + xx * yy) / 2
    return moment / area, area


def series_check(lines):
    """Fit inverse wavelength on 1/n² with a free intercept and slope. No clock input."""
    training = [r for r in lines if 12 <= int(r["n"]) <= 18 and r["blended"] == "0"]
    x = [1 / int(r["n"]) ** 2 for r in training]
    y = [1 / float(r["quiet_A"]) for r in training]
    xbar, ybar = mean(x), mean(y)
    slope = sum((a - xbar) * (b - ybar) for a, b in zip(x, y, strict=True)) / sum(
        (a - xbar) ** 2 for a in x
    )
    intercept = ybar - slope * xbar

    def prediction(n):
        return 1 / (intercept + slope / n**2)

    return {
        "fit_n": [int(r["n"]) for r in training],
        "limit_A": 1 / intercept,
        "rms_training_A": sqrt(
            mean((prediction(int(r["n"])) - float(r["quiet_A"])) ** 2 for r in training)
        ),
        "held_out": [
            {
                "n": int(r["n"]),
                "observed_A": float(r["quiet_A"]),
                "calculated_A": prediction(int(r["n"])),
                "calculated_minus_observed_A": prediction(int(r["n"])) - float(r["quiet_A"]),
            }
            for r in lines
            if int(r["n"]) in (19, 20)
        ],
    }


def matched_work(r_sun, r_lab, local_clock_energy, lapse=1):
    """Energy difference measured at the reference receiver after matching the two lab preparations."""
    s, l, e, n = map(rational, (r_sun, r_lab, local_clock_energy, lapse))
    return n * e * (s - l)


def passive_transport(slopes):
    """Mean excess passive mass in H-atom masses, divided by the end-point coordinate clock ratio."""
    binding = ION_HZ * H / EV_J
    fraction = binding / ((PROTON_U + ELECTRON_U) * EV_PER_U - binding)
    return tuple(fraction * rational(s) for s in slopes)


def blind_gain():
    """First-order response of I/(hν16) per unit threshold response for the existing six-term interaction."""
    _, profile = blind_tests()
    o, p, _ = profile["responses"]
    optical = (NU12 * o + (NU16 - NU12) * p) / NU16
    return (profile["threshold"] - optical) / profile["threshold"]


def direct_lab_limits(lower_gap):
    # The n=24 field fit refers to 2S(F=1). 1 GHz below the summed
    # frequencies covers that offset, the centroid convention and printed errors.
    # An upper photon bound uses 910 Å with a stated half-Å support allowance.
    low = (NU12 + lower_gap - 10**9) / (NU16 + REF_ALLOWANCE_HZ)
    high = C * 10**10 / ((F(910) - F(1, 2)) * (NU16 - REF_ALLOWANCE_HZ))
    return low, high


def floats(interval):
    return list(map(float, interval))


@lru_cache(maxsize=1)
def solar():
    spectra = profiles()
    lines = rows("parenti_lines.csv")
    ephemeris = {r["date"]: F(r["earth_sun_au"]) for r in rows("earth_sun.csv")}
    qs = spectra["curdt_quietsun"]
    center, area = line_centroid(qs, 937.40, 938.20)
    # First catalogued high Lyman member with a quiet-Sun entry, inside this search window.
    bound97 = max(((x, y) for x, y in qs if 914.20 <= x <= 914.38), key=lambda p: p[1])[0]
    parenti = {int(r["n"]): r for r in lines}
    epochs = [
        ("1997-04-20", "curdt_quietsun", F(str(center)), F(str(bound97)), 19),
        ("1999-10-09", "parenti_qs", F(parenti[6]["quiet_A"]), F(parenti[20]["quiet_A"]), 20),
    ]
    lab_lo = ION_HZ / (NU16 + REF_ALLOWANCE_HZ)
    lab_hi = ION_HZ / (NU16 - REF_ALLOWANCE_HZ)
    wide_u = (potential("1.017"), potential("0.983", 3_000_000))
    earth_binding, earth_clock = coulomb_gaps(1, 1)
    results = []
    for day, profile, ref, line, n in epochs:
        u = potential(ephemeris[day])
        solar_binding, solar_clock = coulomb_gaps(1 + u, 1)
        h_ratio = LAB_RATIO * (solar_binding / solar_clock) / (earth_binding / earth_clock)
        lo, hi = energy_bracket(ref, line, BLUE)
        nominal = secant((lo, hi), (LAB_RATIO, LAB_RATIO), (u, u))
        blue, red = (band(spectra[profile], x, x + 1) for x in (909.5, 935.5))
        scenarios = []
        # β/(1−β) bounds both signs of the relativistic differential Doppler factor.
        for pad, velocity, plasma in [
            ("0.05", 5, "0"),
            ("0.10", 20, "0.001"),
            ("0.20", 50, "0.010"),
        ]:
            speed = 1000 * velocity
            extra = F(plasma) / (NU16 * H / EV_J)
            a, b = energy_bracket(
                ref,
                line,
                BLUE,
                wavelength_error=pad,
                relative_shift=F(speed, C - speed),
                energy_error=F(2, 10**8),
            )
            a, b = a - extra, b + extra
            scenarios.append(
                {
                    "pad_A": float(pad),
                    "relative_km_s": velocity,
                    "energy_allowance_eV": float(plasma),
                    "coefficient": floats(secant((a, b), (lab_lo, lab_hi), wide_u)),
                }
            )
        comparisons = {
            label: floats(secant((lo, hi), direct_lab_limits(gap), wide_u))
            for label, gap in (("n24", N24_FROM_2S_F1), ("n8d", F("770649561570.9") * 1000))
        }
        results.append(
            {
                "date": day,
                "profile": profile,
                "reference_A": float(ref),
                "hajduch_edge_A": float(ref / h_ratio),
                "standard_edge_A": float(ref / LAB_RATIO),
                "bound_A": float(line),
                "n": n,
                "blue_band_A": [909.5, 910.5],
                "blue_band_mean": mean(blue),
                "red_band_mean": mean(red),
                "band_mean_ratio": mean(blue) / mean(red),
                "band_sample_counts": [len(blue), len(red)],
                "delta_u": float(u),
                "ratio": floats((lo, hi)),
                "coefficient": floats(nominal),
                "fractional_change": floats((lo / LAB_RATIO - 1, hi / LAB_RATIO - 1)),
                "earth_equivalent_work_eV": floats(
                    matched_work(r, LAB_RATIO, NU16 * H / EV_J) for r in (lo, hi)
                ),
                "mean_passive_mass_scaled_in_H": floats(passive_transport(nominal)),
                "unit_response_wavelength_A": float(-u * LAB_EDGE),
                "unit_response_earth_equivalent_eV": float(-u * ION_HZ * H / EV_J),
                "scenarios": scenarios,
                "two_laboratory_limits": comparisons["n24"],
                "direct_8d_laboratory_limits": comparisons["n8d"],
            }
        )
    controls = {}
    for key, samples in spectra.items():
        blue, red = (band(samples, x, x + 1) for x in (909.5, 935.5))
        controls[key] = {
            "blue_native": mean(blue) if blue else None,
            "red_native": mean(red) if red else None,
        }
    return {
        "laboratory_edge_A": float(LAB_EDGE),
        "laboratory_ratio": float(LAB_RATIO),
        "laboratory_reference_A": float(F(C * 10**10, NU16)),
        "terrestrial_two_limit_ratio": floats(direct_lab_limits(N24_FROM_2S_F1)),
        "delta_u_height_orbit_range": floats(wide_u),
        "quiet_sun": results,
        "band_controls": controls,
        "series_check": series_check(lines),
        "reference_profile_checks": {
            "curdt_integrated_native_A": area,
            "curdt_center_narrow_A": line_centroid(qs, 937.50, 938.10)[0],
            "parenti_single_center_A": line_centroid(spectra["window_929.04"], 937.40, 938.20)[0],
            "parenti_single_integral_native_A": line_centroid(
                spectra["window_929.04"], 937.40, 938.20
            )[1],
        },
    }


def solar_report():
    from simulator.evidence import Reading, Score, paired_report

    r = solar()
    obs = []
    for epoch in r["quiet_sun"]:
        for label, limit in (
            ("shortest continuum-band wavelength", float(BLUE)),
            ("resolved bound-line wavelength", epoch["bound_A"]),
        ):
            obs.append(Reading(epoch["date"] + " " + label, limit))

    def score(field):
        pred = [e[field] for e in r["quiet_sun"] for _ in range(2)]
        margins = [
            (p - v.value) * (1 if i % 2 == 0 else -1)
            for i, (p, v) in enumerate(zip(pred, obs, strict=True))
        ]
        return Score(pred, min(margins) >= 0, {"smallest_inward_margin_A": min(margins)})

    return paired_report(
        "solar-hydrogen-continuum-window",
        "https://doi.org/10.1051/0004-6361:20053431",
        "The predicted edge lies between the continuum band's short edge and a resolved bound H line on both quiet-Sun dates, conditional on source identification and common transfer.",
        "General relativity with local atomic physics",
        "Å",
        obs,
        score("hajduch_edge_A"),
        score("standard_edge_A"),
        family="General relativity",
        limit_senses=["lower", "upper"] * len(r["quiet_sun"]),
    )


def laboratory():
    data = []
    for row in rows("shock.csv"):
        wl = int(row["wavelength_A"])
        s = LAB_EDGE / wl - 1
        lo, hi, order = cross_section(s)
        ref = stobbe(s)
        data.append(
            {
                "wavelength_A": wl,
                "observed_Mb": float(row["cross_section_Mb"]),
                "finite_Mb": float((lo + hi) / 2),
                "certificate_Mb": floats((lo, hi)),
                "order": order,
                "stobbe_Mb": ref,
            }
        )
    return data


def lab_controls():
    """Cancel common intensity scale in a held-out wavelength ratio and profile the report's envelopes."""
    data = laboratory()
    by_wavelength = {r["wavelength_A"]: r for r in data}
    blue, red = by_wavelength[712], by_wavelength[910]
    obs_ratio = blue["observed_Mb"] / red["observed_Mb"]
    pred_ratio = blue["finite_Mb"] / red["finite_Mb"]
    scales = [r["observed_Mb"] / r["finite_Mb"] for r in data]
    missed = []
    for r, scale in zip(data, scales, strict=True):
        wl = r["wavelength_A"]
        if wl <= 850:
            lower, upper = (0.85, 1.06) if wl >= 750 else (0.93, 1.12)
            if not lower <= scale <= upper:
                missed.append(wl)
    return {
        "observed_712_over_910": obs_ratio,
        "predicted_712_over_910": pred_ratio,
        "excess_712_over_910_fraction": obs_ratio / pred_ratio - 1,
        "compatible_common_gain": [max(scales) / 1.20, min(scales) / 0.80],
        "interior_regional_misses_A": missed,
    }


def lab_report():
    from simulator.evidence import Reading, Score, paired_report

    data = laboratory()
    obs = [Reading(str(r["wavelength_A"]) + " Å", r["observed_Mb"]) for r in data]

    def score(pred):
        differences = [v.value - p for v, p in zip(obs, pred, strict=True)]
        ratios = [d / p for d, p in zip(differences, pred, strict=True)]
        outside = [r["wavelength_A"] for t, r in zip(ratios, data, strict=True) if abs(t) > 0.20]
        reading = [
            r["wavelength_A"]
            for d, r in zip(differences, data, strict=True)
            if abs(d) > 0.2 * r["observed_Mb"]
        ]
        return Score(
            pred,
            not outside,
            {
                "outside_theory_envelope_count": len(outside),
                "outside_reading_envelope_count": len(reading),
                "max_abs_observed_minus_model_over_model": max(map(abs, ratios)),
            },
        )

    return paired_report(
        "hydrogen-photoionization-cross-section",
        "https://ntrs.nasa.gov/citations/19750021904",
        "All 19 absolute mean cross sections inside ±20% of the prediction, following the report figure's envelope. Shared systematic errors.",
        "Coulomb photoionization (Stobbe)",
        "Mb",
        obs,
        score([r["finite_Mb"] for r in data]),
        score([r["stobbe_Mb"] for r in data]),
        family="Quantum mechanics",
    )
