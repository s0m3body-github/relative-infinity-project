"""Two independent shear components seen by the three GW170817 instruments."""

import json
from itertools import starmap
from math import cos, radians, sin, sqrt
from operator import mul
from pathlib import Path
from statistics import mean

from simulator.comparison import Reading, Score, paired_report

HERE = Path(__file__).resolve().parent
SITES = ("H1", "L1", "V1")


def archive():
    return json.loads((HERE / "data/gw170817.json").read_text())


def dot(x, y):
    return sum(starmap(mul, zip(x, y, strict=True)))


def sky_basis(ra, dec, gmst):
    a = ra - gmst
    return (
        (cos(a) * cos(dec), sin(a) * cos(dec), sin(dec)),
        (-sin(a), cos(a), 0),
        (-cos(a) * sin(dec), -sin(a) * sin(dec), cos(dec)),
    )


def arm_terms(arm, sky):
    east, north = (dot(arm, v) for v in sky[1:])
    return (east**2 - north**2, 2 * east * north, east**2 + north**2)


def antenna(station, sky):
    x, y = (arm_terms(station[k], sky) for k in ("x_arm", "y_arm"))
    return [(u - v) / 2 for u, v in zip(x, y)]


def donor_weights(tensors):
    (hx, hy), (lx, ly), (vx, vy) = tensors
    det = lx * vy - ly * vx
    if not det:
        raise ValueError("The donor antenna vectors must span two polarizations")
    return (hx * vy - hy * vx) / det, (lx * hy - ly * hx) / det


def as_complex(values):
    return [complex(*v) for v in values]


def components(z):
    return [z.real, z.imag]


def covariance(samples):
    zs = list(samples)
    if len(zs) < 3:
        raise ValueError("At least three independent windows are required")
    center = mean(z.real for z in zs) + 1j * mean(z.imag for z in zs)
    dev = [z - center for z in zs]
    xx = sum(z.real**2 for z in dev) / (len(zs) - 1)
    xy = sum(z.real * z.imag for z in dev) / (len(zs) - 1)
    yy = sum(z.imag**2 for z in dev) / (len(zs) - 1)
    return [[xx, xy], [xy, yy]], center


def squared_distance(z, cov):
    (xx, xy), (_, yy) = cov
    det = xx * yy - xy**2
    if not (xx > 0 and det > 0):
        raise ValueError("The two-quadrature covariance must be positive definite")
    return (yy * z.real**2 - 2 * xy * z.real * z.imag + xx * z.imag**2) / det


def noise_analysis(event, controls, weights, calibration=True):
    """Residual H - aL - bV with correlated components and a finite noise sample."""
    a, b = weights
    mix = (1, -a, -b)
    residual = dot(mix, event)
    background = [dot(mix, w) for w in controls]
    cov, center = covariance(background)
    n = len(controls)
    # The noise mean is estimated on disjoint windows, including its uncertainty.
    noise = [[v * (1 + 1 / n) for v in row] for row in cov]
    full = [row.copy() for row in noise]
    if calibration:
        for z, coeff, gain, phase in zip(event, mix, (0.07, 0.07, 0.10), (3, 3, 10)):
            for change in (gain * coeff * z, 1j * radians(phase) * coeff * z):
                x = components(change)
                for i in range(2):
                    for j in range(2):
                        full[i][j] += x[i] * x[j]
    # 2(n-1)/(n-2) F(2,n-2), evaluated by the exact two-numerator-df quantile.
    threshold = (n - 1) * (0.05 ** (-2 / (n - 2)) - 1)
    residual -= center
    return {
        "residual": components(residual),
        "noise_mean": components(center),
        "noise_covariance": noise,
        "residual_covariance": full,
        "threshold": threshold,
        "noise_squared_distance": squared_distance(residual, noise),
        "squared_distance": squared_distance(residual, full),
        "controls": n,
    }


def report(data=None):
    if data is None:
        data = archive()
    sky = sky_basis(data["ra"], data["dec"], data["gmst"])
    responses = [antenna(data["stations"][s], sky) for s in SITES]
    a, b = donor_weights([v[:2] for v in responses])
    other = donor_weights([data["stations"][s]["lal_tensor"] for s in SITES])
    event = as_complex(data["event"]["scores"])
    controls = [as_complex(w["scores"]) for w in data["controls"]]
    centers = [covariance(group)[1] for group in zip(*controls)]
    corrected = [z - m for z, m in zip(event, centers)]
    h, l, v = corrected
    hcov, _ = covariance(w[0] for w in controls)
    obs = [
        Reading(k, x, sqrt(hcov[i][i]))
        for i, (k, x) in enumerate(zip(("in phase", "in quadrature"), components(h)))
    ]

    def score(weights):
        analysis = noise_analysis(event, controls, weights)
        analysis["donor_weights"] = list(weights)
        analysis["donor_contributions"] = [
            components(w * z) for w, z in zip(weights, (l, v))
        ]
        predictions = components(dot(weights, (l, v)))
        metrics = {
            k: analysis[k]
            for k in (
                "noise_squared_distance",
                "squared_distance",
                "threshold",
                "controls",
            )
        }
        passed = metrics["noise_squared_distance"] <= metrics["threshold"]
        return Score(predictions, passed, metrics), analysis

    hajduch, details = score((a, b))
    standard, reference_details = score(other)
    breathe = responses[0][2] / responses[1][2]
    result = paired_report(
        "gw170817-hanford-quadratures",
        "https://dcc.ligo.org/LIGO-P1700349/public",
        "Both signed Hanford quadratures inside the joint 95% disjoint-window noise prediction ellipse.",
        "General relativity, LAL tensor antennae at the optical sky position",
        "Livingston background quadrature RMS",
        obs,
        hajduch,
        standard,
        family="General relativity",
    )
    result.update(
        network=details,
        reference_network=reference_details,
        zero_response=noise_analysis(event, controls, (0, 0)),
        pure_breathing_from_L1=noise_analysis(event, controls, (breathe, 0)),
        breathing_donor_weight=breathe,
        subbands=data["subbands"],
        sensitivities=data["sensitivities"],
    )
    return result
