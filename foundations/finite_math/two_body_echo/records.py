"""Exterior gravity measured by Westphal et al., and the Moody–Paik spatial trace."""

import csv
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from math import hypot, sqrt
from statistics import fmean

from gravity.tungsten_phase.apparatus import G, G_SIGMA
from .extract import DATA
from .harmonics import force_sum, order_for, tail
from .gradiometer import MEASUREMENT, prediction, spatial_bound

WESTPHAL = "https://arxiv.org/abs/2009.09546v2"
MOODY = MEASUREMENT["source"]
D, A = F("4.2"), F("1.6")  # mm
M_SOURCE, M_TEST = F("92.1"), F("90.7")  # mg
FORCE_TOL = M_TEST * F("0.003")  # fN, from 3e-12 m/s² (discussion, 350 hours)
K = F(str(G)) * M_SOURCE * M_TEST * 10**9  # fN mm²


def rows(name):
    with (DATA / name).open(newline="") as f:
        return list(csv.DictReader(f))


def inverse_variance(traces):
    weights = [1 / float(row["se_1e11"]) ** 2 for row in traces]
    return (
        sum(w * float(r["g_1e11"]) for w, r in zip(weights, traces, strict=True))
        / sum(weights),
        1 / sqrt(sum(weights)),
    )


def calibrated(observed, unit_shape):
    left, right = fmean(unit_shape[:8]), fmean(unit_shape[-8:])
    gain = (fmean(observed[:8]) - fmean(observed[-8:])) / (left - right)
    offset = fmean(observed[-8:]) - gain * right
    return [gain * u + offset for u in unit_shape], gain, offset


def band_means(seq):
    return [fmean(seq[i : i + 16]) for i in (8, 24, 40)]


def err_rms(a, b):
    return sqrt(fmean((x - y) ** 2 for x, y in zip(a, b, strict=True)))


@lru_cache
def experiment():
    traces = rows("gold_traces.csv")
    others = [r for r in traces if r["figure3"] == "0"]
    (selected,) = (r for r in traces if r["figure3"] == "1")
    pooled, pooled_se = inverse_variance(traces)
    transferred, transferred_se = inverse_variance(others)
    bins = rows("gold_force.csv")
    r = [F(row["distance_mm"]) for row in bins]
    y = [float(row["force_fn"]) for row in bins]
    n = order_for(D, A, K, FORCE_TOL)
    shapes = {
        "finite": [float(sum(force_sum(D, A, 1, x, n)) / 2) for x in r],
        "inverse_square": [float(1 / x**2) for x in r],
        "affine": list(map(float, r)),
    }
    out = {
        "force_bins": len(bins),
        "trace_counts": list(Counter(r["run"] for r in traces).values()),
        "selected_trace_g": float(selected["g_1e11"]),
        "selected_trace_se": float(selected["se_1e11"]),
        "calibration_traces": len(others),
        "transferred_g": transferred,
        "transferred_se": transferred_se,
        "pooled_g": pooled,
        "pooled_se": pooled_se,
        "external_g": G * 1e11,
        "external_se": G_SIGMA * 1e11,
        "absolute_offset_pct": 100 * (pooled / (G * 1e11) - 1),
        "order": n,
        "tolerance_fn": float(FORCE_TOL),
        "tail_fn": float(tail(D, A, K, n)[1]),
        "previous_tail_fn": float(tail(D, A, K, n - 1)[0]),
        "observed_bands_fn": band_means(y),
        "distance_mm": list(map(float, r)),
        "force_fn": y,
    }
    out["bands_mm"] = [f"{float(r[i]):.2f}–{float(r[i+15]):.2f}" for i in (8, 24, 40)]
    for key, shape in shapes.items():
        curve, gain, offset = calibrated(y, shape)
        ys = band_means(curve)
        out.update(
            {
                key + "_curve_fn": curve,
                key + "_gain": gain,
                key + "_offset_fn": offset,
                key + "_bands_fn": ys,
                key + "_rms_fn": err_rms(ys, band_means(y)),
                key + "_bin_rms_fn": err_rms(curve[8:-8], y[8:-8]),
            }
        )
    return out


def force_shape():
    from simulator.evidence import Reading, Score, paired_report

    d = experiment()
    observed = [
        Reading(mm + " mm", v)
        for mm, v in zip(d["bands_mm"], d["observed_bands_fn"], strict=True)
    ]

    def score(key):
        return Score(
            d[key + "_bands_fn"],
            d[key + "_rms_fn"] < d["affine_rms_fn"],
            {
                "rms_fN": d[key + "_rms_fn"],
                "affine_rms_fN": d["affine_rms_fn"],
                "gain_fN_mm2": d[key + "_gain"],
                "offset_fN": d[key + "_offset_fn"],
                "held_out_bins": 48,
            },
        )

    return paired_report(
        "gold-sphere-force-shape",
        WESTPHAL,
        "Three held-out band means must beat the affine force fitted on the same end bins. Descriptive shape comparison.",
        "Newtonian inverse-square force",
        "fN",
        observed,
        score("finite"),
        score("inverse_square"),
        family="Newtonian gravity",
    )


def gravity_transfer():
    from simulator.evidence import Reading, Score, paired_report

    d = experiment()
    pull = (d["transferred_g"] - d["selected_trace_g"]) / hypot(
        d["transferred_se"], d["selected_trace_se"]
    )
    result = Score(
        [d["transferred_g"]],
        abs(pull) <= 1.96,
        {
            "signed_pull": pull,
            "calibration_se": d["transferred_se"],
            "calibration_segments": d["calibration_traces"],
            "external_G": d["external_g"],
            "pooled_minus_external_pct": d["absolute_offset_pct"],
        },
    )
    return paired_report(
        "gold-sphere-gravity-transfer",
        WESTPHAL,
        "Transfer 28 other segment strengths to the highlighted run-1 segment within 1.96 combined statistical errors.",
        "Newtonian monopole",
        "10⁻¹¹ m³ kg⁻¹ s⁻²",
        [Reading("13.5 h segment", d["selected_trace_g"], d["selected_trace_se"])],
        result,
        result,
        family="Newtonian gravity",
    )


def gradient_trace():
    from simulator.evidence import Reading, Score, paired_report

    d = prediction()
    observed = fmean(MEASUREMENT["stable_axis_after_gyro_E"].values())
    half_width = MEASUREMENT["total_2sigma_E"]  # includes the shared metrology

    def score(key):
        value = d[key]
        return Score(
            [value],
            abs(value - observed) <= half_width,
            {
                "two_sigma_E": half_width,
                "geometry_remainder_bound_E": float(spatial_bound()),
                "authors_finite_baseline_E": MEASUREMENT["authors_baseline_E"],
            },
        )

    return paired_report(
        "lead-pendulum-gradient-sum",
        MOODY,
        "Predict stable-axis average before the finite-baseline subtraction within the published total two-sigma budget.",
        "Newtonian field at six proof-mass locations",
        "E",
        [Reading("In-phase RMS gradient sum", observed, half_width / 2)],
        score("leading_E"),
        score("full_E"),
        family="Newtonian gravity",
    )
