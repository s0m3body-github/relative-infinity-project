"""Published Earth free-fall tests and a two-composition-charge transfer."""

from math import hypot, sqrt
from pathlib import Path

from gravity.orbits.geodetic.material.records import DATA as FLIGHT_DATA
from simulator.evidence import Reading, Score, paired_report, rows

from .exchange import metric_eotvos

DATA = Path(__file__).parent / "data"


def reversal():
    """Fit an offset fixed to the pendulum and a sign-changing material signal."""
    data = rows(DATA / "seattle_runs.csv")
    results = {}
    for axis in ("north", "west"):
        means = []
        variances = []
        counts = []
        for orientation in ("Ti-Be", "Be-Ti"):
            group = [r for r in data if r["orientation"] == orientation]
            weights = [1 / float(r[axis + "_se"]) ** 2 for r in group]
            means.append(
                sum(float(r[axis]) * w for r, w in zip(group, weights, strict=True))
                / sum(weights)
            )
            variances.append(1 / sum(weights))
            counts.append(len(group))
        results[axis] = {
            "counts": counts,
            "orientation_means": means,
            "frame_offset": sum(means) / 2,
            "be_minus_ti": (means[1] - means[0]) / 2,
            "reversal_stat_se": sqrt(sum(variances)) / 2,
        }
    return results


def seattle_controls():
    data = rows(DATA / "seattle_budget.csv")
    return {
        axis: {
            "from_printed_corrections": float(data[0][axis])
            - sum(float(r[axis]) for r in data[1:-1]),
            "published_corrected": float(data[-1][axis]),
            "from_printed_errors": hypot(*(float(r[axis + "_se"]) for r in data[:-1])),
            "published_total_se": float(data[-1][axis + "_se"]),
        }
        for axis in ("north", "west")
    }


def rubidium_controls():
    data = rows(DATA / "rubidium_budget.csv")
    independent = [r for r in data if r["level"] == "component"]
    published = next(r for r in data if r["level"] == "systematic total")
    return {
        "component_shifts": sum(float(r["shift"] or 0) for r in independent),
        "component_errors_quadrature": hypot(*(float(r["se"]) for r in independent)),
        "published_shift": float(published["shift"]),
        "published_systematic_se": float(published["se"]),
    }


def observations():
    data = {r["pair"]: r for r in rows(DATA / "earth_fall.csv")}
    flight = next(
        r
        for r in rows(FLIGHT_DATA / "microscope_joint.csv")
        if r["instrument"] == "SUEP"
    )
    data["Ti-Pt"] = dict(flight, eta=flight["estimate"], unit_power="-15", total="")
    return data


def uncertainty(record):
    if record["total"]:
        return float(record["total"])
    return hypot(float(record["stat"]), float(record["syst"]))


def measured(pair):
    if pair not in ("Be-Ti", "Rb85-Rb87"):
        raise ValueError(f"No ground experiment registered for {pair}")
    is_be = pair == "Be-Ti"
    case, source, setting = (
        (
            "be-ti-material-fall",
            "Schlamminger et al. (2008), Eq. 2",
            "Be minus Ti, Earth",
        )
        if is_be
        else (
            "rb-isotope-material-fall",
            "Asenbaum et al. (2020), main result and Table I",
            "Rb-85 minus Rb-87, Earth",
        )
    )
    data = observations()[pair]
    obs = float(data["eta"])
    se = uncertainty(data)
    power = int(data["unit_power"])

    def score(p):
        return Score(
            [p], abs(p - obs) <= 1.96 * se, {"signed_standard_errors": (p - obs) / se}
        )

    result = paired_report(
        case,
        source,
        "Within 1.96 published combined standard errors.",
        "GR universal free fall",
        f"Eötvös ratio in units of 10^{power}",
        [Reading(setting, obs, se)],
        score(float(metric_eotvos() * 10 ** (-power))),
        score(0.0),
        family="Universal motion of closed matter",
    )
    if is_be:
        result.update(
            six_run_reversal=reversal(), acceleration_budget=seattle_controls()
        )
    else:
        result.update(
            stat=float(data["stat"]),
            syst=float(data["syst"]),
            shift_budget=rubidium_controls(),
        )
    return result


def composition():
    data = rows(DATA / "composition.csv")
    charge = {}
    for r in data:
        if r["atomic_mass_u"]:
            mass = float(r["atomic_mass_u"])
            charge[r["sample"]] = (
                float(r["baryon_number"]) / mass,
                float(r["proton_number"]) / mass,
            )
        else:
            charge[r["sample"]] = (float(r["baryons_per_u"]), float(r["protons_per_u"]))

    def difference(first, second):
        return tuple(a - b for a, b in zip(charge[first], charge[second], strict=True))

    return {
        "Ti-Pt": charge["Ti-Pt"],
        "Be-Ti": difference("Be", "Ti"),
        "Rb85-Rb87": difference("Rb85", "Rb87"),
    }


def fit_pair(training, target, design, data):
    """Infer effective terrestrial charges in units of 10^-12 with full covariance."""

    def pico(key):
        r = data[key]
        scale = 10 ** (int(r["unit_power"]) + 12)
        return float(r["eta"]) * scale, uncertainty(r) * scale

    (a, b), (c, d) = (design[k] for k in training)
    det = a * d - b * c
    inverse = ((d / det, -b / det), (-c / det, a / det))
    y, sigma = zip(*(pico(k) for k in training), strict=True)
    beta = [sum(i * v for i, v in zip(row, y, strict=True)) for row in inverse]
    cov = [
        [
            sum(x * z * s * s for x, z, s in zip(row, col, sigma, strict=True))
            for col in inverse
        ]
        for row in inverse
    ]
    target_row = design[target]
    weights = [
        sum(x * row[j] for x, row in zip(target_row, inverse, strict=True))
        for j in range(2)
    ]
    pred = sum(w * v for w, v in zip(weights, y, strict=True))
    error = hypot(*(w * s for w, s in zip(weights, sigma, strict=True)))
    obs, target_error = pico(target)
    return {
        "calibration": list(training),
        "target": target,
        "design_determinant": det,
        "beta": beta,
        "covariance": cov,
        "correlation": cov[0][1] / sqrt(cov[0][0] * cov[1][1]),
        "training_eta": list(y),
        "training_se": list(sigma),
        "calibration_coefficients": weights,
        "prediction": pred,
        "prediction_se": error,
        "observed": obs,
        "observed_se": target_error,
        "prediction_minus_observed": pred - obs,
        "combined_pull": (pred - obs) / hypot(error, target_error),
    }


def transfer():
    data = observations()
    design = composition()
    training = ("Ti-Pt", "Be-Ti")
    rb = "Rb85-Rb87"
    result = fit_pair(training, rb, design, data)
    b, z = design["Ti-Pt"]
    # Wagner et al. Table 2 uses 0.99865 and 1.00107 for the two baryon ratios.
    alternative = dict(design)
    alternative["Be-Ti"] = (0.99865 - 1.00107, design["Be-Ti"][1])
    return dict(
        result,
        rb_prediction=result["prediction"],
        rb_prediction_se=result["prediction_se"],
        observed_rb=result["observed"],
        rb_tabulated_shift=rubidium_controls()["published_shift"],
        designs=design,
        ti_pt_invisible_beta_z_per_beta_b=-b / z,
        alternative_be_ti_tabulation=fit_pair(training, rb, alternative, data),
        earlier_terrestrial_data_to_flight=fit_pair(
            ("Be-Ti", rb), "Ti-Pt", design, data
        ),
    )
