"""Transfer measured terrestrial free fall to an extra passive weight of electronic binding."""

from collections import Counter
from fractions import Fraction as F
from math import hypot, sqrt

from gravity.material_universality.records import composition, observations, uncertainty
from quantum.electron_current.field_analysis import dot, solve
from simulator.evidence import Reading, Score, paired_report, rows

from .constants import DATA, EV_PER_U

ATOMIC_U = {
    k: F(v)
    for k, v in {
        "Be": "9.0121831",
        "Al": "26.9815",
        "Ti": "47.867",
        "V": "50.9415",
        "Pt": "195.084",
        "Rh": "102.9055",
        "Rb85": "84.91178974",
        "Rb87": "86.90918053",
        "K39": "38.963706486",
    }.items()
}
PAIRS = {
    "Ti-Pt": ("Ti alloy", "Pt alloy"),
    "Be-Ti": ("Be", "Ti"),
    "Rb85-Rb87": ("Rb85", "Rb87"),
    "Rb87-K39": ("Rb87", "K39"),
}


def element_sums():
    totals = {}
    for r in rows(DATA / "ionizations.csv"):
        name = r["element"]
        counts = totals.setdefault(
            name,
            {
                "ionization_eV": F(0),
                "known_error_sum_eV": F(0),
                "unknown_error_energy_eV": F(0),
                "stages": 0,
                "missing_errors": 0,
                "provenance": Counter(),
            },
        )
        assert int(r["charge"]) == counts["stages"]
        energy = F(r["energy_eV"])
        counts["ionization_eV"] += energy
        counts["stages"] += 1
        counts["provenance"][r["flag"]] += 1
        if r["quoted_uncertainty_eV"]:
            counts["known_error_sum_eV"] += F(r["quoted_uncertainty_eV"])
        else:
            counts["missing_errors"] += 1
            counts["unknown_error_energy_eV"] += energy
    return totals


def mass_fractions(totals, field):
    fractions = {}
    for sample, mass in ATOMIC_U.items():
        element = sample.rstrip("0123456789")
        fractions[sample] = -totals[element][field] / (mass * EV_PER_U)
    fractions["Ti alloy"] = (
        90 * fractions["Ti"] + 6 * fractions["Al"] + 4 * fractions["V"]
    ) / 100
    fractions["Pt alloy"] = (90 * fractions["Pt"] + 10 * fractions["Rh"]) / 100
    return fractions


def eotvos(left, right, beta):
    # Each material's passive mass divided by its measured inertial mass.
    acceleration_left = 1 + beta * left
    acceleration_right = 1 + beta * right
    return (
        2
        * (acceleration_left - acceleration_right)
        / (acceleration_left + acceleration_right)
    )


def fit(design, measured):
    size = len(next(iter(design.values())))
    normal = [[F(0)] * size for _ in range(size)]
    rhs = [F(0)] * size
    for pair, row in design.items():
        eta, sigma = measured[pair]
        for i in range(size):
            rhs[i] += row[i] * eta / sigma**2
            for j in range(size):
                normal[i][j] += row[i] * row[j] / sigma**2
    coefficients = solve(
        normal, [[v] + [F(i == j) for j in range(size)] for i, v in enumerate(rhs)]
    )
    return [r[0] for r in coefficients], [r[1:] for r in coefficients]


def gravitation():
    totals = element_sums()
    fractions = mass_fractions(totals, "ionization_eV")
    missing = mass_fractions(totals, "unknown_error_energy_eV")
    quoted = []
    for symbol in totals:
        shifted = {
            k: {"error": v["known_error_sum_eV"] if k == symbol else F(0)}
            for k, v in totals.items()
        }
        quoted.append(mass_fractions(shifted, "error"))
    prior = composition()
    prior["Rb87-K39"] = (
        F(87) / ATOMIC_U["Rb87"] - F(39) / ATOMIC_U["K39"],
        F(37) / ATOMIC_U["Rb87"] - F(19) / ATOMIC_U["K39"],
    )
    data = observations()
    rb_k = rows(DATA / "rb_k.csv")[0]
    data[rb_k["pair"]] = rb_k
    design = {}
    measured = {}
    materials = {}
    for pair, (a, b) in PAIRS.items():
        diff = fractions[a] - fractions[b]
        design[pair] = [*(F(str(x)) for x in prior[pair]), diff]
        record = data[pair]
        scale = F(10) ** int(record["unit_power"])
        eta = F(record["eta"]) * scale
        se = F(str(uncertainty(record))) * scale
        measured[pair] = (eta, se)
        materials[pair] = {
            "fraction_difference": float(diff),
            "eta": float(eta),
            "se": float(se),
            "single_coefficient": float(eta / diff),
            "single_coefficient_se": float(abs(se / diff)),
            "unit_shell_eta": float(eotvos(fractions[a], fractions[b], 1)),
            "remove_unknown_error_stages_delta": float(missing[b] - missing[a]),
            "sum_quoted_error_sensitivity": float(
                sum(abs(q[a] - q[b]) for q in quoted)
            ),
        }
    one, cov1 = fit({k: [v[2]] for k, v in design.items()}, measured)
    all_three, cov3 = fit(design, measured)
    target = rb_k["pair"]
    training, cov = fit({k: v for k, v in design.items() if k != target}, measured)
    row = design[target]
    forecast = dot(row, training)
    model_se = sqrt(dot(row, [dot(c, row) for c in cov]))
    eta, obs_se = map(float, measured[target])
    return {
        "elements": {
            k: {j: float(v) if isinstance(v, F) else v for j, v in r.items()}
            for k, r in totals.items()
        },
        "materials": materials,
        "one_coefficient": float(one[0]),
        "one_coefficient_se": sqrt(cov1[0][0]),
        "three_coefficients": list(map(float, all_three)),
        "three_coefficient_se": [sqrt(cov3[i][i]) for i in range(3)],
        "three_coefficient_covariance": [list(map(float, c)) for c in cov3],
        "held_out_rb_k": {
            "forecast": float(forecast),
            "prediction_se": model_se,
            "pull": (float(forecast) - eta) / hypot(model_se, obs_se),
        },
    }


def rb_k_fall():
    fractions = mass_fractions(element_sums(), "ionization_eV")
    record = rows(DATA / "rb_k.csv")[0]
    measured, se = float(record["eta"]), float(record["total"])
    scale = 10 ** (-int(record["unit_power"]))

    def score(p):
        residual = (p - measured) / se
        return Score([p], abs(residual) <= 1.96, {"signed_standard_errors": residual})

    a, b = (fractions[s] for s in PAIRS[record["pair"]])
    report = paired_report(
        "rb-k-shell-fall",
        "Albers et al. (2020), final result and Table 2",
        "Within 1.96 published combined standard errors.",
        "GR universal free fall",
        "Eötvös ratio in units of 1e-7",
        [Reading("rubidium-87 minus potassium-39", measured, se)],
        score(float(eotvos(a, b, 0)) * scale),
        score(0.0),
        family="Universal motion of closed matter",
    )
    budget = rows(DATA / "rb_k_budget.csv")
    unit = float(eotvos(a, b, 1))
    report.update(
        unit_shell_eta=unit,
        unit_shell_minus_observed=unit - measured / scale,
        stat=float(record["stat"]) / scale,
        syst=float(record["syst"]) / scale,
        published_bias=-1.28e-6,
        sum_printed_corrections=sum(float(v["correction"]) for v in budget),
        component_errors_quadrature=hypot(*(float(v["se"]) for v in budget)),
    )
    return report
