"""Free fall of a closed body, the pooled MICROSCOPE measurement and individual controls."""

import csv
from fractions import Fraction as F
from math import hypot, sqrt
from pathlib import Path

from gravity.solar_free_fall.finite_work import charge
from simulator.evidence import Reading, Score, paired_report

from .rotor import ZERO, boost_x, evaluate

DATA = Path(__file__).parent / "data"


def segment_fit(rows, axis, method):
    values = [float(r[f"{axis}_{method}"]) for r in rows]
    weights = [1 / float(r[f"se_{axis}_{method}"]) ** 2 for r in rows]
    norm = sum(weights)
    mean = sum(v * w for v, w in zip(values, weights, strict=True)) / norm
    return {
        "weighted_mean": mean,
        "stat_se": 1 / sqrt(norm),
        "weighted_systematic": sum(
            w * float(r["systematic"]) for w, r in zip(weights, rows, strict=True)
        )
        / norm,
        "chi2_about_mean": sum(
            w * (v - mean) ** 2 for w, v in zip(weights, values, strict=True)
        ),
        "dof": len(rows) - 1,
    }


def electromagnetic_contrast(estimate, total_error):
    # Touboul et al. section 2: mass fractions and element-averaged A. The semiempirical
    # nuclear response is the approximation used in the existing Seattle solar study.
    def mixture(components):
        return sum(F(w) * sum(charge(z, F(a))) / 2 for w, z, a in components)

    ti = mixture([(".90", 22, "47.9"), (".06", 13, "27.0"), (".04", 23, "50.9")])
    pt = mixture([(".90", 78, "195.1"), (".10", 45, "102.9")])
    contrast = float(ti - pt)
    return {
        "Q_ti": float(ti),
        "Q_pt": float(pt),
        "difference": contrast,
        "earth_gain": estimate * 1.0e-15 / contrast,
        "earth_gain_se": total_error * 1.0e-15 / abs(contrast),
    }


def monopole_ratio(mass):
    """Weight from a metric variation, inertia from momentum under a unit-time boost."""
    at_rest = (1, 0, 0, 0)
    slab = evaluate([ZERO], [at_rest], [mass], 0, exact=True)
    moving = boost_x(at_rest)
    boosted = evaluate([ZERO], [moving], [mass], 0, exact=True)
    inertia = boosted.outgoing[0][1] / moving[1]
    return sum(slab.stress[i][i] for i in range(4)) / inertia


def free_fall():
    with (DATA / "microscope_joint.csv").open() as f:
        pooled = {r["instrument"]: r for r in csv.DictReader(f)}
    with (DATA / "microscope_segments.csv").open() as f:
        segments = list(csv.DictReader(f))
    primary = pooled["SUEP"]
    obs = float(primary["estimate"])
    se = hypot(float(primary["stat"]), float(primary["syst"]))
    # Apply the closed-body monopole result with the masses measured before launch.
    # The two illustrative rotors are tested independently of these real materials.
    masses = {side: F(primary[f"{side}_mass_kg"]) for side in ("outer", "inner")}
    ti, pt = (monopole_ratio(m) for m in masses.values())
    pred = float(2 * (ti - pt) / (ti + pt) * 10**15)

    def score(p):
        return Score(
            [p], abs(p - obs) <= 1.96 * se, {"signed_standard_errors": (p - obs) / se}
        )

    result = paired_report(
        "microscope-material-fall",
        "Touboul et al. (2022), final Ti–Pt and Pt–Pt results",
        "Predict the final Ti-minus-Pt ratio within 1.96 combined published standard errors.",
        "GR universal free fall for the two flight alloys",
        "Eötvös ratio in units of 10^-15",
        [Reading(primary["material_pair"], obs, se)],
        score(pred),
        score(0.0),
        family="Universal motion of closed matter",
    )
    result.update(
        stat=float(primary["stat"]),
        syst=float(primary["syst"]),
        proof_masses_kg={side: float(m) for side, m in masses.items()},
        proof_mass_weight_over_inertia=[float(ti), float(pt)],
        reference_pair={
            k: float(pooled["SUREF"][k]) for k in ("estimate", "stat", "syst")
        },
        segments={},
        electromagnetic_sensitivity=electromagnetic_contrast(obs, se),
    )
    for instrument in pooled:
        rows = [r for r in segments if r["instrument"] == instrument]
        result["segments"][instrument] = {
            "count": len(rows),
            "fits": {
                f"{axis}_{method}": segment_fit(rows, axis, method)
                for axis in ("x", "z")
                for method in ("adam", "mecm")
            },
            "by_mode": {
                mode: segment_fit([r for r in rows if r["mode"] == mode], "x", "adam")
                for mode in ("V2", "V3")
            },
        }
    return result
