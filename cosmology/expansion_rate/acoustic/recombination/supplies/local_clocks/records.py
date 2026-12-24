"""Terrestrial transmission, optical-frequency drifts and the dated free-fall measurement."""

import csv
import itertools
import json
from collections import defaultdict
from fractions import Fraction as F
from math import hypot, sqrt
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report

from ...scalar.bounds import charges
from . import flight
from . import material as m

HERE = Path(__file__).parent
ORBIT = HERE.parents[5] / "clocks/solar_potential/earth_sun.csv"
DONOR = -3.1
DONOR_SE = 3.4
STANDARD = (
    "Fixed electron and nuclear masses, magnetic moments and fine-structure constant"
)


def table(path):
    with path.open() as stream:
        return list(csv.DictReader(stream))


def weighted_rows():
    def key(r):
        return r["start"], r["end"], r["code"]

    inputs = {key(r): r for r in table(HERE / "bipm-windows.csv")}
    weights = {key(r): r for r in table(HERE / "weights.csv")}
    if inputs.keys() != weights.keys():
        raise ValueError("Mismatch between dated clocks and their GLS weights")
    return [
        (v, tuple(float(weights[k][q]) for q in ("drift_weight", "annual_weight")))
        for k, v in inputs.items()
    ]


def zero_leakage():
    """Largest absolute response to a unit offset of one clock or one time window."""
    sums = defaultdict(float)
    for r, w in weighted_rows():
        for j, q in enumerate(w):
            sums[j, r["code"]] += q
            sums[j, r["start"], r["end"]] += q
    return max(map(abs, sums.values()))


def clock_contrast():
    totals = [0.0, 0.0]
    for r, w in weighted_rows():
        value = float(r["clock_minus_tt"]) - float(r["reference_offset"])
        for j, q in enumerate(w):
            totals[j] += value * q
    return totals


def network_covariance():
    # Project the published uncertainty budget with the same two contrasts.
    A = [[0.0, 0.0], [0.0, 0.0]]
    shared = defaultdict(lambda: [0.0, 0.0])
    for r, w in weighted_rows():
        ua, ub, link = (float(r[k]) for k in ("type_a", "type_b", "link"))
        code = r["code"]
        for j, v in enumerate(w):
            for i, z in enumerate(w):
                A[j][i] += v * z * (ua * ua - link * link + 1 / 12)
            shared["systematic", code][j] += v * ub
            for sign, endpoint in ((-1, "start"), (1, "end")):
                # Digits four and five of the BIPM code identify the laboratory.
                shared["link", code[3:5], r[endpoint]][j] += sign * v * link / sqrt(2)
    for w in shared.values():
        for j, v in enumerate(w):
            for i, z in enumerate(w):
                A[j][i] += v * z
    return A


def systematic_bounds():
    """Sharp slope uncertainty for the archived weights and each stated type-B model."""
    totals = defaultdict(lambda: defaultdict(lambda: defaultdict(float)))
    for r, w in weighted_rows():
        code = r["code"]
        ref = r["systematic_ref"]
        # A bracketed citation is local to the issue. Splitting repeated citations
        # can only enlarge the bound when their physical evaluation is identical.
        ref = ref if ref.startswith("T") else (r["issue"], ref)
        labels = {
            "single instrument zero": "",
            "frequency recommendations": r["reference_year"],
            "evaluation reports and frequency recommendations": (
                ref,
                r["reference_year"],
            ),
            "arbitrary per evaluation": (r["start"], r["end"]),
        }
        for name, label in labels.items():
            totals[name][code][label] += w[0] * float(r["type_b"])
    variances = {
        name: sum(sum(abs(v) for v in group.values()) ** 2 for group in clocks.values())
        for name, clocks in totals.items()
    }
    statistical = network_covariance()[0][0] - variances["single instrument zero"]
    return {name: sqrt(statistical + value) for name, value in variances.items()}


def optical_components(rows):
    """Origins identifiable from optical ratios alone at exactly the same dates."""
    dates = defaultdict(set)
    groups = []
    for r in rows:
        if int(r["optical"]):
            dates[r["start"], r["end"]].add((r["clock"], r["reference_year"]))
    for nodes in dates.values():
        connected = nodes.copy()
        remaining = []
        for group in groups:
            if group.isdisjoint(nodes):
                remaining.append(group)
            else:
                connected.update(group)
        groups = [*remaining, connected]
    clock_eras = defaultdict(list)
    for index, group in enumerate(groups):
        for clock, era in group:
            clock_eras[clock].append((era, index))
    steps = []
    for clock, eras in sorted(clock_eras.items()):
        eras.sort()
        for (before, first), (after, second) in itertools.pairwise(eras):
            if first == second:
                steps.append([clock, before, after])
    return {
        "simultaneous_windows": sum(len(v) > 1 for v in dates.values()),
        "components": sorted(sorted([c, e] for c, e in g) for g in groups),
        "measurable_individual_steps": steps,
    }


def physical():
    orbit = {
        r["role"]: F(r["range_au"])
        for r in table(ORBIT)
        if r["role"] in ("perihelion", "aphelion")
    }
    solar = json.loads((HERE / "sun.json").read_text())
    profiles = {
        n: m.scattering(s, orbit["perihelion"], orbit["aphelion"])
        for n, s in solar.items()
    }
    center = profiles["AAG21"]
    gain = (center[1][1] + center[2][1]) / 2
    branches = json.loads((HERE / "boundaries.json").read_text(), parse_float=F)
    matter = charges()
    result = {}
    for name, p in branches.items():
        d, x, v = p["coupling"], p["x"], p["velocity_per_year"]
        rate = m.clock_rate(d, x, v, gain)
        u = d * x * x * gain**2 / 2
        amplitudes = []
        gains = []
        for _, peri, aph in profiles.values():
            amplitudes.extend(
                (
                    m.solar_amplitude(d, x, peri[2], aph[0]),
                    m.solar_amplitude(d, x, peri[0], aph[2]),
                )
            )
            gains.extend((peri[0], aph[2]))
        omega = p["mass_eV"] * 31557600 / F("6.582119569e-16")
        energy = v * v + omega * omega * x * x
        curvature = d * energy + (d * energy / (2 * omega)) ** 2
        conversion = m.force_per_clock(u, d, *matter)
        result[name] = {
            "drift_1e17_per_year": float(rate * 10**17),
            "max_secular_screening_per_year": float(
                max(
                    abs(m.clock_rate(d, x, v, f) - m.clock_rate(d, x, v, 1))
                    for f in gains
                )
            ),
            "max_abs_secular_curvature_per_year2": float(curvature),
            "annual_half_amplitude": float(
                m.solar_amplitude(d, x, center[1][1], center[2][1])
            ),
            "annual_interval": [float(min(amplitudes)), float(max(amplitudes))],
            "eta_ti_minus_pt": float(m.fall_ratio(u, d, *matter)),
            "force_per_log_clock": float(conversion),
            "eta_change_per_year": float(conversion * rate),
        }
    return {
        "branches": result,
        "majorant": float(max(s for s, _, _ in profiles.values())),
        "maximum_deficit": float(
            max(1 - g[0] for _, p, a in profiles.values() for g in (p, a))
        ),
        "maximum_first_remainder": float(
            max(
                m.born_error(1 - g[0], s, 1)
                for s, p, a in profiles.values()
                for g in (p, a)
            )
        ),
    }


def score(value, observed, se, forecast_se=0.0):
    z = (value - observed) / hypot(se, forecast_se)
    return Score(
        [value], abs(z) <= 1.96, {"signed_residual_se": z, "forecast_se": forecast_se}
    )


def drift():
    obs, _ = clock_contrast()
    se = sqrt(network_covariance()[0][0])
    r = paired_report(
        "optical-fountain-electron-drift",
        "BIPM TT(BIPM25) and Circular T, 78 identical optical and caesium evaluation intervals outside PTB.",
        "Signed difference from the PTB Yb+ E3/Cs drift within 1.96 combined standard errors. The fixed-constants reference has zero input error.",
        STANDARD,
        "10^-17 per year in log(optical/Cs)",
        [Reading("Neutral Sr and Yb lattices versus Cs fountains", obs, se)],
        score(DONOR, obs, se, DONOR_SE),
        score(0.0, obs, se),
        family="Atomic frequency ratios",
    )
    branches = physical()["branches"]
    r["frozen_phase_scores"] = {}
    fits = json.loads((HERE / "clock-fits.json").read_text())
    for name in ("high", "red positive", "red negative"):
        p = branches[name]["drift_1e17_per_year"]
        r["frozen_phase_scores"][name] = {
            label: {
                "prediction": p,
                "residual": p - f["drift"],
                "signed_se": (p - f["drift"]) / f["errors"][0],
            }
            for label, f in [
                ("primary", fits["bipm"]),
                ("new zero per era", fits["checks"]["instrument and reference era"]),
            ]
        }
    r["drift_annual_covariance"] = network_covariance()
    r["systematic_correlation_se_bounds"] = systematic_bounds()
    r["optical_calibration_graph"] = optical_components(
        table(HERE / "bipm-windows.csv") + table(HERE / "additional-optical.csv")
    )
    return r


def annual():
    high = physical()["branches"]["high"]
    obs, se = -18.0, 86.0
    f = json.loads((HERE / "clock-fits.json").read_text())["ptb"]
    projected = f["printed_table_fit"]

    def harmonic_branch(branch):
        return (
            branch["annual_half_amplitude"] * 1e18 * projected["orbit_projection"]
            + 10 * branch["drift_1e17_per_year"] * projected["drift_leakage_years"]
        )

    p = harmonic_branch(high)
    r = paired_report(
        "strontium-solar-electron-field",
        "Schwarz et al. (2020), published Sr/Cs annual coefficient, Eq. 3 and Table II.",
        "Project the frozen clock drift and orbital response on the published cosine dates and require agreement within 1.96 reported standard errors.",
        STANDARD,
        "10^-18 in fractional Sr/Cs at perihelion",
        [Reading("2017–2019 PTB strontium and two caesium fountains", obs, se)],
        score(p, obs, se),
        score(0.0, obs, se),
        family="Atomic frequency ratios",
    )
    r.update(
        intrinsic_amplitude_1e18=high["annual_half_amplitude"] * 1e18,
        cosine_drift_leakage_years=projected["drift_leakage_years"],
        branch_cosine_amplitudes_1e18={
            n: harmonic_branch(b) for n, b in physical()["branches"].items()
        },
        joint_detrended_amplitude_1e18=f["joint"]["coefficients"][1] * 10,
        joint_detrended_se_1e18=sqrt(f["joint"]["covariance"][1][1]) * 10,
        material_interval_1e18=[a * 1e18 for a in high["annual_interval"]],
        table_amplitude_1e18=f["printed_table_fit"]["coefficients"][0] * 10,
        table_amplitude_se_1e18=10 * sqrt(f["printed_table_fit"]["covariance"][0][0]),
    )
    return r


def force():
    branches = physical()["branches"]
    # Use the range over the monotone field trial in this study. At present
    # excess below 1e-9 the departure from the zero-field tangent is <1e-9 relative.
    conversion = branches["red positive"]["force_per_log_clock"]
    pred = conversion * DONOR * 0.01
    forecast_se = abs(conversion) * DONOR_SE * 0.01
    f = flight.estimates()["SUEP"]["adam"]
    obs = f["slope"]
    se = hypot(f["slope_error"], f["systematic_slope_upper"])
    r = paired_report(
        "microscope-electron-force-drift",
        "Touboul et al. (2022), 19 Ti–Pt ADAM in-phase segments and dated orbital ranges in Tables 3, 5, 7 and 11.",
        "Secular slope with a free constant within 1.96 combined standard errors, allowing arbitrary cross-segment correlations of reported systematics.",
        STANDARD,
        "10^-15 per year in Ti minus Pt differential fall",
        [Reading("19 Ti–Pt segments, 2017–2018", obs, se)],
        score(pred, obs, se, forecast_se),
        score(0.0, obs, se),
        family="Material free fall",
    )
    r.update(
        statistical_se=f["slope_error"],
        systematic_se_upper=f["systematic_slope_upper"],
        frozen_phase_predictions={
            n: b["eta_change_per_year"] * 1e15 for n, b in branches.items()
        },
    )
    return r


if __name__ == "__main__":
    print(
        json.dumps(
            {
                "material": physical(),
                "clock": drift(),
                "solar": annual(),
                "free_fall": force(),
                "flight_checks": flight.estimates(),
            },
            indent=2,
            allow_nan=False,
        )
    )
