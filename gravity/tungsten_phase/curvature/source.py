"""Reconstruct the two source-layer heights from the unmarked part of the published field."""

import csv
from dataclasses import replace
from fractions import Fraction
from functools import partial
from math import fsum, sqrt

from gravity.quantum_exchange import bridge
from gravity.tungsten_phase import action, apparatus as a, newtonian
from quantum.electron_current.field_analysis import solve

from . import gravity


def cloud_bands():
    with (gravity.DATA / "cloud_marks.csv").open(newline="") as stream:
        return [
            (float(r["bottom_m"]), float(r["top_m"])) for r in csv.DictReader(stream)
        ]


def training_fields(field):
    bands = cloud_bands()
    # Keep the transition at the red/black strokes out of the calibration.
    return [
        (z, az * 1e6)
        for z, az in zip(field.z[::4], field.a[::4], strict=True)
        if all(z < lo - 0.004 or z > hi + 0.004 for lo, hi in bands)
    ]


def layer_field(z, columns, setup):
    # Height increases upward. Fig. 1b uses downward g, which decreases with height.
    return -a.G * 1e6 * newtonian.acceleration(z, setup, columns)


def fit_layers(training, setup=a.NOMINAL, start=(0.49, 0.73)):
    """Unweighted least squares on graphic coordinates, in micro-m/s². No phase input."""
    layer = partial(
        layer_field,
        columns=newtonian.cylinder_columns(setup.cylinder_circle_scale, 2),
        setup=setup,
    )
    params = [*start, 0.0, -3.0]

    def prediction(z, h1, h2, offset, slope):
        return layer(z - h1) + layer(z - h2) + offset + slope * (z - 0.5)

    def residuals(p):
        return [v - prediction(z, *p) for z, v in training]

    eps = 1e-5
    for _ in range(32):
        residual = residuals(params)
        jacobian = [
            [(layer(z - h - eps) - layer(z - h + eps)) / (2 * eps) for h in params[:2]]
            + [1.0, z - 0.5]
            for z, _ in training
        ]
        cols = list(zip(*jacobian))
        normal = [[fsum(a * b for a, b in zip(x, y)) for y in cols] for x in cols]
        step = [
            v
            for v, in solve(
                normal, [[fsum(a * b for a, b in zip(x, residual))] for x in cols]
            )
        ]
        if max(map(abs, step)) < 1e-8:
            break
        old = fsum(v * v for v in residual)
        for half in range(15):
            trial = [p + delta / 2**half for p, delta in zip(params, step, strict=True)]
            if fsum(v * v for v in residuals(trial)) < old:
                params = trial
                break
        else:
            raise ArithmeticError("Source-height calibration stalled")
    else:
        raise ArithmeticError("Source-height calibration did not converge")
    return tuple(params)


def field_errors(field, params, setup=a.NOMINAL):
    train = training_fields(field)
    bands = cloud_bands()
    inside = [
        (z, az * 1e6)
        for z, az in zip(field.z, field.a, strict=True)
        if any(lo <= z <= hi for lo, hi in bands)
    ]
    h1, h2, offset, slope = params
    columns = newtonian.cylinder_columns(setup.cylinder_circle_scale, 2)

    def rms(rows):
        return sqrt(
            fsum(
                (
                    sum(layer_field(z - h, columns, setup) for h in (h1, h2))
                    + offset
                    + slope * (z - 0.5)
                    - az
                )
                ** 2
                for z, az in rows
            )
            / len(rows)
        )

    return len(train), rms(train), len(inside), rms(inside)


def source_phases(heights, pulses, method, panels=4, setup=a.NOMINAL):
    """Source-only adjacent phases in one fixed configuration, averaged over both recoil signs."""
    T = pulses.period
    # A universal active mass and the probe's passive mass come from the same weak action.
    if method == "potential":
        mass = float(bridge.source_mass(Fraction(str(a.RECOIL_MASS)) * bridge.C**2))
        factor = a.G * float(bridge.source_mass(bridge.C**2)) * mass / a.HBAR

        def response(u, v, sign, triangle):
            return sign * fsum(
                p - q
                for h in heights
                for p, q in zip(
                    action.layer_potential(u - h, setup, panels),
                    action.layer_potential(v - h, setup, panels),
                )
            )

    elif method == "force":
        factor = a.G * a.K
        columns = newtonian.cylinder_columns(setup.cylinder_circle_scale, panels)

        def response(u, v, sign, triangle):
            return triangle * fsum(
                w * newtonian.acceleration(v + f * (u - v) - h, setup, columns)
                for f, w in a.gauss4(0, 1, 1)
                for h in heights
            )

    else:
        raise ValueError(f"Unknown source response {method}")
    times = a.gauss4(0, T, panels) + a.gauss4(T, 2 * T, panels)
    absolute = []
    for cloud in range(3):
        apex = pulses.lower_apex + cloud * pulses.spacing
        terms = []
        for t, w in times:
            base = apex - pulses.fall_g * (t - T - pulses.apex_after_middle) ** 2 / 2
            for sign in (-1, 1):
                vr = sign * gravity.RECOIL_SPEED
                terms.append(
                    w
                    / 2
                    * response(
                        base + vr * min(t, T),
                        base + vr * max(0, t - T),
                        sign,
                        min(t, 2 * T - t),
                    )
                )
        absolute.append(
            -factor * fsum(terms)
        )  # upward force to the published downward readout
    return absolute


def source_adjacent(heights, pulses, method, panels=4, setup=a.NOMINAL):
    low, middle, high = source_phases(heights, pulses, method, panels, setup)
    return middle - low, high - middle


def transfer_gradient(heights, pulses, slope, lower_reading, lower_error):
    """Infer a common height on the local branch using only the lower gradiometer."""
    scale = a.K * pulses.period**2 * pulses.spacing * 1e-6

    def gradients(apex):
        pair = source_adjacent(heights, replace(pulses, lower_apex=apex), "potential")
        return tuple(v / scale + slope for v in pair)

    def invert(value):
        lo, hi = pulses.lower_apex - 0.010, pulses.lower_apex + 0.010
        if not gradients(lo)[0] < value < gradients(hi)[0]:
            raise ValueError(
                "Lower gradiometer does not bracket the local height branch"
            )
        for _ in range(32):
            mid = (lo + hi) / 2
            if gradients(mid)[0] < value:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    return [
        dict(
            lower_input=target,
            inferred_apex_m=height,
            predicted_upper=gradients(height)[1],
        )
        for target in (
            lower_reading - lower_error,
            lower_reading,
            lower_reading + lower_error,
        )
        for height in [invert(target)]
    ]
