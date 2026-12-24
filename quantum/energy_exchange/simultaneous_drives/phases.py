"""Predict the phase on Q3 using only separate Q2 and Q4 calibrations."""

import cmath
import csv
from bisect import bisect_left
from dataclasses import dataclass
from fractions import Fraction
from math import fsum, log, pi, sqrt
from pathlib import Path
from statistics import NormalDist

from quantum.electron_current.field_analysis import dot, solve


@dataclass(frozen=True)
class Datum:
    amplitude: float
    phase: float
    error: float


@dataclass(frozen=True)
class Forecast:
    phase_q2: tuple
    phase_q4: tuple
    predictions: tuple
    covariance: tuple


def load_data(number=float):
    tracks = {"Q2": [], "Q4": [], "both": []}
    path = Path(__file__).with_name("data") / "phase_per_gate.csv"
    with path.open(newline="") as stream:
        for r in csv.DictReader(stream):
            tracks[r["drives"]].append(
                Datum(
                    number(r["amplitude"]),
                    number(r["phase_rad"]),
                    number(r["fit_error_rad"]),
                )
            )
    joint = tracks.pop("both")
    return tracks, joint


def local_phase(p, q):
    """Reunite two phase alternatives after two commuting local gap updates."""
    principal = cmath.phase(cmath.exp(1j * p) * cmath.exp(1j * q))
    return principal + 2 * pi * round((p + q - principal) / (2 * pi))


def equal_slots(p, q):
    """Alternate the two requested equal-duration drives at the single-drive service rate."""
    return local_phase(p / 2, q / 2)


def mixed_phase(a, b, joint_at_point_three):
    """Leading even-in-each-voltage mixed term, in rad/gate at the reference setting."""
    return joint_at_point_three * ((a / 0.30) * (b / 0.30)) ** 2


def interpolation(rows, amplitude, exponent):
    levels = [d.amplitude for d in rows]
    weights = [0] * len(rows)
    if amplitude == 0:
        return weights  # induced phase uses the idle reference
    i = bisect_left(levels, amplitude)
    if i < len(levels) and levels[i] == amplitude:
        weights[i] = 1
    elif 0 < i < len(levels):
        lo, hi = levels[i - 1] ** exponent, levels[i] ** exponent
        weights[i] = (amplitude**exponent - lo) / (hi - lo)
        weights[i - 1] = 1 - weights[i]
    else:
        raise ValueError(f"No independent control bracket for amplitude {amplitude}")
    return weights


def shared_error_witness(service):
    """Exact bounds on the marginal error multiples needed for one consistent set of 25 phases."""
    singles, joint = load_data(Fraction)
    controls = singles["Q2"] + singles["Q4"]
    weights = [
        [
            service * w
            for track in (singles["Q2"], singles["Q4"])
            for w in interpolation(track, r.amplitude, 2)
        ]
        for r in joint
    ]
    residuals = [
        r.phase - dot(row, [c.phase for c in controls])
        for r, row in zip(joint, weights)
    ]
    # Each row alone gives a necessary lower bound, even for arbitrarily correlated errors.
    lower = max(
        abs(e) / (r.error + dot(row, [c.error for c in controls]))
        for e, r, row in zip(residuals, joint, weights)
    )
    # Project onto the linear closure using squared standardized distance as a convenient
    # choice of witness. Feasibility then follows directly from marginal corrections.
    gram = [
        [
            sum(x * y * c.error**2 for x, y, c in zip(left, right, controls))
            + (joint[i].error ** 2 if i == j else 0)
            for j, right in enumerate(weights)
        ]
        for i, left in enumerate(weights)
    ]
    dual = [v for v, in solve(gram, [[r] for r in residuals])]
    control_changes = [
        c.error**2 * dot(col, dual) for c, col in zip(controls, zip(*weights))
    ]
    adjusted = [c.phase + change for c, change in zip(controls, control_changes)]
    joint_changes = [dot(row, adjusted) - r.phase for row, r in zip(weights, joint)]
    multiples = [
        x / d.error for x, d in zip(control_changes + joint_changes, controls + joint)
    ]
    return lower, max(map(abs, multiples)), multiples


def forecast(singles, joint, exponent=2, service=1.0):
    """Propagate each reused single-drive reading into the full joint covariance."""
    phases = {}
    weights = {}
    for drive, rows in singles.items():
        weights[drive] = [interpolation(rows, d.amplitude, exponent) for d in joint]
        phases[drive] = tuple(dot(w, [d.phase for d in rows]) for w in weights[drive])
    covariance = []
    for i, d in enumerate(joint):
        row = []
        for j in range(len(joint)):
            shared = fsum(
                weights[k][i][n] * weights[k][j][n] * c.error**2
                for k, rows in singles.items()
                for n, c in enumerate(rows)
            )
            row.append(service**2 * shared + (d.error**2 if i == j else 0))
        covariance.append(tuple(row))
    predictions = tuple(
        local_phase(service * a, service * b)
        for a, b in zip(phases["Q2"], phases["Q4"], strict=True)
    )
    return Forecast(phases["Q2"], phases["Q4"], predictions, tuple(covariance))


def contrast(residual, covariance, shape):
    """GLS for observed minus predicted = coefficient × shape, with fixed calibration."""
    inverse_residual, inverse_shape = zip(
        *solve(covariance, list(zip(residual, shape, strict=True)))
    )
    information = dot(shape, inverse_shape)
    coefficient = dot(shape, inverse_residual) / information
    error = 1 / sqrt(information)
    width = NormalDist().inv_cdf(0.975) * error
    chi2 = dot(residual, inverse_residual)
    return {
        "chi2_zero": chi2,
        "coefficient": coefficient,
        "standard_error": error,
        "lower95": coefficient - width,
        "upper95": coefficient + width,
        "chi2_with_coefficient": chi2 - coefficient**2 * information,
    }


def forecast_high(residuals, covariance, shape, train, test):
    """Fit one residual law on the low drives and propagate shared controls into the high drives."""
    cov_train = [[covariance[i][j] for j in train] for i in train]
    x_train = [shape[i] for i in train]
    inverse_x = [v for v, in solve(cov_train, [[v] for v in x_train])]
    variance = 1 / dot(x_train, inverse_x)
    weights = [variance * v for v in inverse_x]
    coefficient = dot(weights, [residuals[i] for i in train])
    cross = {j: dot(weights, [covariance[i][j] for i in train]) for j in test}
    pred = [shape[i] * coefficient for i in test]
    errors = [residuals[i] - v for i, v in zip(test, pred, strict=True)]
    cov = [
        [
            covariance[i][j]
            + variance * shape[i] * shape[j]
            - shape[i] * cross[j]
            - shape[j] * cross[i]
            for j in test
        ]
        for i in test
    ]
    inverse_e = [v for v, in solve(cov, [[v] for v in errors])]
    return {
        "low_drive_coefficient": coefficient,
        "low_drive_standard_error": sqrt(variance),
        "high_predicted_excess_rad": pred,
        "high_observed_minus_forecast_rad": errors,
        "high_forecast_error_covariance_rad2": cov,
        "high_chi2": dot(errors, inverse_e),
    }


@dataclass(frozen=True)
class PowerLaw:
    coefficient: float
    exponent: float
    chi2: float
    covariance: list

    def value(self, amplitude):
        return self.coefficient * amplitude**self.exponent

    def derivatives(self, amplitude):
        if amplitude == 0:
            return (0.0, 0.0)
        return (amplitude**self.exponent, self.value(amplitude) * log(amplitude))


def power_law(rows):
    """Signed c A^alpha fitted in phase units, with the single-scan fit errors as weights."""

    def profile(exponent):
        x = [r.amplitude**exponent / r.error for r in rows]
        y = [r.phase / r.error for r in rows]
        c = dot(x, y) / dot(x, x)
        return fsum((yi - c * xi) ** 2 for xi, yi in zip(x, y)), c

    lo, hi = 0.25, 4.0
    for _ in range(90):
        left, right = (2 * lo + hi) / 3, (lo + 2 * hi) / 3
        if profile(left)[0] < profile(right)[0]:
            hi = right
        else:
            lo = left
    exponent = (lo + hi) / 2
    if not 0.251 < exponent < 3.999:
        raise ValueError("The power-law exponent reached the search boundary")
    chi2, c = profile(exponent)
    slopes = [
        [
            (r.amplitude**exponent) / r.error,
            c * r.amplitude**exponent * log(r.amplitude) / r.error,
        ]
        for r in rows
    ]
    cols = list(zip(*slopes))
    cov = solve([[dot(a, b) for b in cols] for a in cols], [[1, 0], [0, 1]])
    return PowerLaw(c, exponent, chi2, cov)


def power_forecast(singles, joint):
    fits = {k: power_law(track) for k, track in singles.items()}
    phases = {
        k: tuple(fit.value(r.amplitude) for r in joint) for k, fit in fits.items()
    }
    covariance = []
    for i, a in enumerate(joint):
        row = []
        for j, b in enumerate(joint):
            shared = 0.0
            for fit in fits.values():
                da, db = fit.derivatives(a.amplitude), fit.derivatives(b.amplitude)
                shared += dot(da, [dot(line, db) for line in fit.covariance])
            row.append(shared + (a.error**2 if i == j else 0))
        covariance.append(tuple(row))
    predictions = tuple(p + q for p, q in zip(phases["Q2"], phases["Q4"], strict=True))
    return Forecast(phases["Q2"], phases["Q4"], predictions, tuple(covariance)), fits
