"""Independently timed Virgo rotor and photon forces on one suspended mirror."""

from bisect import bisect_right
from cmath import phase
from math import cos, pi, sin, sqrt
from pathlib import Path
from statistics import mean

from simulator.comparison import Reading, Score, paired_report, rows

HERE = Path(__file__).resolve().parent
LIMIT = 11.0704976935
TIMING_US = 16.8
RAD_PER_US_MRAD = 2 * pi / 1000
LIGHT_TIME = 3000 / 299792458


def source_phase(freq, reflection):
    """Phase in mrad relative to the independently observed rotor (positive FFT frequency)."""
    r = reflection
    if not -1 < r <= 1:
        raise ValueError("The steady response must be regular")
    angle = 2 * pi * freq * LIGHT_TIME
    delay = complex(cos(angle), -sin(angle))
    return 1000 * phase((r + delay) / (1 + r * delay))


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def _solve(matrix, rhs):
    """Cholesky solution for the positive definite simultaneous residual covariance."""
    n = len(rhs)
    lower = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1):
            v = matrix[i][j] - sum(lower[i][k] * lower[j][k] for k in range(j))
            lower[i][j] = sqrt(v) if i == j else v / lower[j][j]
    y = []
    for i in range(n):
        y.append((rhs[i] - _dot(lower[i][:i], y)) / lower[i][i])
    x = [0.0] * n
    for i in reversed(range(n)):
        x[i] = (y[i] - sum(lower[k][i] * x[k] for k in range(i + 1, n))) / lower[i][i]
    return x


def reduction(table_30=False):
    data = rows(HERE / "data/phase.csv")
    f = [float(v["Hz"]) for v in data]
    y = [float(v["phase_mrad"]) for v in data]
    sd = [float(v["stat_sd_upper_mrad"]) for v in data]
    optical = [i for i, v in enumerate(data) if v["source"] == "photon"]
    near = [i for i, v in enumerate(data) if v["source"] == "near"]
    controls = [i for i in near if 30 <= round(f[i]) <= 36]
    targets = [i for i in near if 60 <= f[i] <= f[optical[-1]]]
    if table_30:
        y[controls[0]] = float(rows(HERE / "data/table5.csv")[0]["near_low_mrad"])

    def interpolation(freq):
        j = bisect_right([f[i] for i in optical], freq)
        l, h = optical[j - 1 : j + 1]
        w = (freq - f[l]) / (f[h] - f[l])
        return l, h, w

    def load(i):
        l, h, w = interpolation(f[i])
        v = [0.0] * len(data)
        v[i] = 1
        v[l] = w - 1
        v[h] = -w
        return v

    def curve(i):
        l, h, _ = interpolation(f[i])
        return (f[i] - f[l]) * (f[h] - f[i]) / 2

    baseline = [mean(col) for col in zip(*(load(c) for c in controls))]
    design = [[x - y0 for x, y0 in zip(load(i), baseline)] for i in targets]
    residual = [_dot(v, y) for v in design]
    cov = [
        [sum(a * b * e**2 for a, b, e in zip(v, w, sd)) for v in design] for w in design
    ]
    freq0 = mean(f[i] for i in controls)
    # A positive physical or instrumental delay changes predicted phase by -2 pi f tau.
    slopes = [-RAD_PER_US_MRAD * (f[i] - freq0) for i in targets]
    metric_slope = _solve(cov, slopes)
    norm = _dot(slopes, metric_slope)
    slope_weights = [v / norm for v in metric_slope]
    est = _dot(slope_weights, residual)
    phase_weights = [_dot(slope_weights, col) for col in zip(*design)]
    worst_sd = sum(abs(x) * e for x, e in zip(phase_weights, sd))
    curve_slope = sum(abs(w) * curve(i) for w, i in zip(slope_weights, targets))
    curve_slope += abs(sum(slope_weights)) * mean(curve(i) for i in controls)
    # If |B''(f)|<=M, slope bias <= M * curve_slope (mrad and Hz).
    curvatures = []
    for l, m, h in zip(optical, optical[1:], optical[2:]):
        curvatures.append(
            2
            * abs((y[h] - y[m]) / (f[h] - f[m]) - (y[m] - y[l]) / (f[m] - f[l]))
            / (f[h] - f[l])
        )

    def metrics(v):
        offset = max(-TIMING_US, min(TIMING_US, _dot(slope_weights, v)))
        profiled = [val - w * offset for val, w in zip(v, slopes)]
        return {
            "joint_nominal": _dot(v, _solve(cov, v)),
            "joint_profiled": _dot(profiled, _solve(cov, profiled)),
            "timing_shift_us": offset,
            "threshold": LIMIT,
        }

    def optical_at(i):
        low, high, weight = interpolation(f[i])
        return (1 - weight) * y[low] + weight * y[high]

    # The forecast uses the optical curve and low-frequency rotor controls only.
    zero = mean(y[i] - optical_at(i) for i in controls)
    reference = [optical_at(i) + zero for i in targets]

    def solution(reflection):
        origin = mean(source_phase(f[i], reflection) for i in controls)
        shift = [source_phase(f[i], reflection) - origin for i in targets]
        predicted = [base + change for base, change in zip(reference, shift)]
        return {
            "predictions": predicted,
            "predicted_lag_us": _dot(slope_weights, shift),
            "metrics": metrics(
                [y[i] - forecast for i, forecast in zip(targets, predicted)]
            ),
        }

    primary = solution(1)
    return {
        "observed": [Reading(f"{f[i]:.3f} Hz", y[i], sd[i]) for i in targets],
        "primary": primary,
        "reference": reference,
        "reference_metrics": metrics([y[i] - p for i, p in zip(targets, reference)]),
        "stored": solution(-3 / 5),
        "constant_phase_mrad": zero,
        "split": {
            "controls_Hz": [f[i] for i in controls],
            "targets_Hz": [f[i] for i in targets],
        },
        "covariance_mrad2": cov,
        "inferred_lag_us": est,
        "stat_sd_us": 1 / sqrt(norm),
        "worst_correlation_sd_us": worst_sd,
        "timing_allowance_us": TIMING_US,
        "curve_us_per_mrad_per_Hz2": curve_slope,
        "largest_optical_second_difference": max(curvatures),
    }


def height_control(printed):
    table = rows(HERE / "data/table5.csv")
    graph = {
        (row["source"], round(float(row["Hz"]))): float(row["phase_mrad"])
        for row in rows(HERE / "data/phase.csv")
    }
    differences = []
    for row in table:
        near_values = [
            float(row["near_" + k + "_mrad"])
            if printed
            else graph["near", int(row["near_" + k + "_Hz"])]
            for k in ("low", "high")
        ]
        far = float(row["far_mrad"]) if printed else graph["far", int(row["far_Hz"])]
        near = mean(near_values)
        differences.append(far - near)
    low = mean(differences[:2])
    coefficient = (8 / 3) * (1 - 0.0081) * (1 / 1.2666 + 1 / 1.9466)
    return {
        "low_difference_mrad": low,
        "height_mm": low / coefficient,
        "prediction_mrad": near + low,
        "observed_mrad": far,
        "residual_mrad": low - differences[2],
    }


def report():
    data = reduction()
    h = data["primary"]
    reference = Score(
        data["reference"],
        data["reference_metrics"]["joint_profiled"] <= LIMIT,
        data["reference_metrics"],
    )
    result = paired_report(
        "virgo-rotor-phase",
        "https://arxiv.org/abs/2011.03728",
        "Five held-out phases within the joint 95% region with shared timing allowance and linearly interpolated photon calibration.",
        "Newtonian rigid rotor and the photon-calibrated mirror on identical inputs",
        "mrad",
        data["observed"],
        Score(h["predictions"], h["metrics"]["joint_profiled"] <= LIMIT, h["metrics"]),
        reference,
        family="Newtonian gravity",
    )
    result.update(
        {
            k: v
            for k, v in data.items()
            if k not in ("primary", "observed", "reference", "reference_metrics")
        }
    )
    alternate = reduction(table_30=True)
    result["printed_30_Hz_control"] = {
        k: alternate[k]
        for k in ("constant_phase_mrad", "inferred_lag_us", "primary", "stored")
    }
    result["near_far_control"] = {
        "figure": height_control(False),
        "table": height_control(True),
    }
    return result
