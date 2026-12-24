"""Predict cyclotron ratios and propagate their shared calibration through the two ion comparisons."""

import json
from fractions import Fraction as F
from math import hypot

from gravity.quantum_exchange.hydrogen_source.atom import ALPHA, C, H
from simulator.evidence import Reading, Score, paired_report, rows

from .constants import DATA, ELECTRON_U, EV_PER_U, MASS_RATIO

IONS = ("HD+", "H2+")
TRAPS = {r["ion"]: r for r in rows(DATA / "traps.csv")}
EV = F("1.602176634e-19")
PICO = 10**12


def calibrations():
    raw = {
        "p": F(".5037763676701"),
        "d": F("1.0070527379117"),
        "e": ELECTRON_U,
        "eV_per_u": EV_PER_U,
        "inverse_alpha": 1 / ALPHA,
    }
    # p and d are nu(C6+)/nu(p,d). Errors are statistical and systematic.
    errors = {
        "p": (F("8.1e-12"), F("14.4e-12")),
        "d": (F("5.4e-12"), F("6.5e-12")),
        "e": (F("1.6e-14"), 0),
        "eV_per_u": (F(".28"), 0),
        "inverse_alpha": (F(".000000011"), 0),
    }
    for r in rows(DATA / "carbon.csv"):
        key = "I" + r["removed_electron"]
        raw[key] = F(r["ionization_eV"])
        errors[key] = (F(r["se_eV"]), 0)
    for ion, r in TRAPS.items():
        raw[ion] = F(r["frequency_ratio"])
        errors[ion] = (F(r["stat"]), F(r["se_systematic"]))
    return raw, errors


def molecular_energies(ion):
    with (DATA / "rayleigh.json").open() as f:
        sums = json.load(f)[ion]["sums"]

    def center(name):
        return sum(map(F, sums[name])) / 2

    norm = center("norm")
    m1, m2 = MASS_RATIO[ion]
    kinetic = (
        center("electron_kinetic")
        + center("proton_kinetic_unit_mass") / m1
        + center("second_kinetic_unit_mass") / m2
    ) / norm
    potential = center("potential") / norm
    scale = -potential / (2 * kinetic)
    unit = ELECTRON_U * EV_PER_U * ALPHA**2
    t = scale**2 * kinetic * unit
    v = scale * potential * unit
    # Directional average of the computed kinetic and Darwin P² coefficients.
    return {
        "boost_binding_eV": -(5 * t + 4 * v) / 3,
        "rest_binding_eV": -(t + v),
        "static_only_boost_eV": -5 * t / 3,
        "qed_binding_eV": F(TRAPS[ion]["standard_ionization_cm"]) * 100 * H * C / EV,
    }


def masses(raw, carbon_response, follow_electron=False):
    def stripped(charge, electron, response):
        total = sum(raw["I" + str(i)] for i in range(1, charge + 1))
        return 12 - charge * electron + response * total / raw["eV_per_u"]

    e = raw["e"]
    if follow_electron:
        # Sensitivity if the independent electron calibration measures e / m(C5+).
        ratio = e / stripped(5, e, 1)
        e = ratio * stripped(5, 0, carbon_response) / (1 + 5 * ratio)
    c6 = stripped(6, e, carbon_response)
    return raw["p"] * c6 / 6, raw["d"] * c6 / 6, e, stripped(4, e, carbon_response)


def defect(
    ion, raw, binding, carbon_response=1, molecular_response=1, follow_electron=False
):
    """Predicted molecular mass minus the mass inferred from the frequency ratio, in eV/c²."""
    p, d, e, c4 = masses(raw, carbon_response, follow_electron)
    if ion == "HD+":
        unbound = p + d + e
        measured = raw[ion] * c4 / 4
    else:
        unbound = 2 * p + e
        measured = d / raw[ion]
    return (unbound - measured) * raw["eV_per_u"] - molecular_response * binding


def predict_ratio(ion, raw, binding):
    p, d, e, c4 = masses(raw, 1)
    if ion == "HD+":
        return 4 * (p + d + e - binding / raw["eV_per_u"]) / c4
    return d / (2 * p + e - binding / raw["eV_per_u"])


def hartree_scale(raw):
    return (
        raw["e"]
        * raw["eV_per_u"]
        / (ELECTRON_U * EV_PER_U * (ALPHA * raw["inverse_alpha"]) ** 2)
    )


def shifts(function, raw, errors):
    contributions = {}
    for key, pair in errors.items():
        values = []
        for delta in pair:
            if delta:
                hi = function(dict(raw, **{key: raw[key] + delta}))
                lo = function(dict(raw, **{key: raw[key] - delta}))
                values.append([float((a - b) / 2) for a, b in zip(hi, lo, strict=True)])
            else:
                values.append([0.0] * len(function(raw)))
        contributions[key] = values
    return contributions


def mass_record(ion):
    raw, errors = calibrations()
    r = TRAPS[ion]
    origin = F(r["display_origin"])
    measured = float((raw[ion] - origin) * PICO)
    obs_se = float(F(r["total_se"]) * PICO)
    energies = molecular_energies(ion)

    def score(binding, from_hartree):
        def observable(inputs):
            energy = binding * hartree_scale(inputs) if from_hartree else binding
            return [(predict_ratio(ion, inputs, energy) - origin) * PICO]

        prediction = float(observable(raw)[0])
        shifts_by_input = shifts(
            observable, raw, {k: s for k, s in errors.items() if k not in IONS}
        )
        calibration = hypot(*(v[0] for pair in shifts_by_input.values() for v in pair))
        pull = (prediction - measured) / hypot(obs_se, calibration)
        return Score(
            [prediction],
            abs(pull) <= 1.96,
            {"signed_standard_errors": pull, "input_error_ppt": calibration},
        )

    is_hd = ion == "HD+"
    out = paired_report(
        "hd-molecular-binding-mass" if is_hd else "h2-molecular-binding-mass",
        "Rau et al. (2020), HD+ measurement and Extended Data Table 1"
        if is_hd
        else "Fink and Myers (2021), ground-state ratio",
        "Within 1.96 combined measurement and independent mass-calibration standard errors.",
        "Molecular NRQED and relativistic inertia",
        f"1e-12 in frequency ratio minus {float(origin):.9f}",
        [Reading("carbon(4+) / HD+" if is_hd else "H2+ / deuteron", measured, obs_se)],
        score(energies["boost_binding_eV"], True),
        score(energies["qed_binding_eV"], False),
        family="Molecular binding inertia",
    )
    budget = [v for v in rows(DATA / "trap_corrections.csv") if v["experiment"] == ion]
    inferred_errors = shifts(lambda inputs: [defect(ion, inputs, 0)], raw, errors)
    out.update(
        energies_eV={k: float(v) for k, v in energies.items()},
        measured_ratio=r["frequency_ratio"],
        inferred_binding_se_eV=hypot(
            *(v[0] for pair in inferred_errors.values() for v in pair)
        ),
        mass_residual_eV=float(defect(ion, raw, energies["boost_binding_eV"])),
        mass_defect_on_nominal_carbon_eV=float(defect(ion, raw, 0)),
        printed_corrections_sum_ppt=sum(float(v["shift_ppt"] or 0) for v in budget),
        tabulated_uncertainties_quadrature_ppt=hypot(
            *(float(v["se_ppt"] or 0) for v in budget)
        ),
    )
    return out


def mass_transfer():
    raw, errors = calibrations()
    binding = [molecular_energies(j)["boost_binding_eV"] for j in IONS]

    def coefficients(inputs, follow=False):
        energies = [b * hartree_scale(inputs) for b in binding]
        rest = [
            defect(j, inputs, b, follow_electron=follow)
            for j, b in zip(IONS, energies, strict=True)
        ]
        leverage = [
            defect(j, inputs, b, 2, follow_electron=follow) - r
            for j, b, r in zip(IONS, energies, rest, strict=True)
        ]
        return rest, leverage, energies

    def fit(inputs, follow=False):
        (h, f), (c, d), (b, e) = coefficients(inputs, follow)
        det = b * d - c * e
        return (1 + (e * h - b * f) / det, 1 + (d * h - c * f) / det)

    central = list(map(float, fit(raw)))
    variance = shifts(fit, raw, errors)
    se = [hypot(*(v[i] for pair in variance.values() for v in pair)) for i in (0, 1)]
    worst = [
        hypot(
            hypot(*(p[0][i] for p in variance.values())),
            sum(abs(p[1][i]) for p in variance.values()),
        )
        for i in (0, 1)
    ]
    correlation = sum(v[0] * v[1] for pair in variance.values() for v in pair) / (
        se[0] * se[1]
    )
    alternatives = [
        list(map(float, fit(dict(raw, **{"H2+": raw["H2+"] - delta}))))
        for delta in (F("12.3e-12"), F("16.2e-12"))
    ]

    def carbon_slope(charge):
        energy = sum(raw["I" + str(i)] for i in range(1, charge + 1))
        return energy / ((12 - charge * raw["e"]) * EV_PER_U + energy)

    carbon_limit = (1.96 + 0.2) * 1.1e-10 / float(carbon_slope(6) - carbon_slope(3))
    return {
        "carbon_coefficient": central[0],
        "molecular_coefficient": central[1],
        "standard_errors": se,
        "correlation": correlation,
        "max_correlated_systematic_se": worst,
        "carbon_leverage_eV": list(map(float, coefficients(raw)[1])),
        "alternative_state_assignments": alternatives,
        "carbon_6_to_3_unsigned_95_extent": carbon_limit,
        "electron_on_carbon5_sensitivity": list(map(float, fit(raw, True))),
    }
