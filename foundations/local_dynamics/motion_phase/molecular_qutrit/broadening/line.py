"""Standard-library carrier-bin forecast, independent scalar pulse propagation."""

import cmath
import json
from math import cos, exp, hypot, pi, sin, sqrt
from pathlib import Path
from statistics import mean

from ..records import STATES, calibrated, components, folder
from .sequence import A, B, PREP, PI_TIME

CALIBRATION = Path(__file__).with_name("calibration.json")


def pulse(state, levels, seq, spacing=PI_TIME, clock="center"):
    state = list(state)
    for i, angle, phase in seq:
        j = i + 1
        length = angle * PI_TIME
        free = spacing - length if clock == "center" else spacing
        if free < 0:
            raise ValueError("Pulse longer than slot")
        waits = [cmath.exp(-1j * pi * free * e) for e in levels]
        state = [a * w for a, w in zip(state, waits)]
        d = 2 * pi * (levels[j] - levels[i])
        omega = pi / PI_TIME
        f = hypot(d, omega)
        c, s = cos(length * f / 2), sin(length * f / 2) / f
        phase_factor = cmath.exp(1j * pi * phase)
        a, b = state[i], state[j]
        common = cmath.exp(-1j * pi * (levels[i] + levels[j]) * length)
        state[i] = common * (
            (c + 1j * d * s) * a - 1j * omega * s * phase_factor.conjugate() * b
        )
        state[j] = common * ((c - 1j * d * s) * b - 1j * omega * s * phase_factor * a)
        k = 3 - i - j
        state[k] *= cmath.exp(-2j * pi * levels[k] * length)
        state = [a * w for a, w in zip(state, waits)]
    return state


def conditional(widths, means, r, active):
    """Mean and variance of the other detuning at the selected carrier frequency."""
    other = 1 - active
    return (
        means[other] - r * widths[other] * means[active] / widths[active],
        (1 - r * r) * widths[other] ** 2,
    )


def measured_input(rows, state):
    p, z = components(
        {k: mean(v) for k, v in rows[folder(state, "initial")].items()}, "initial"
    )
    out = [[complex(p[i]) if i == j else 0j for j in range(3)] for i in range(3)]
    for (i, j), v in z.items():
        out[i][j] = complex(*v)
        out[j][i] = out[i][j].conjugate()
    return out


def carrier_parameters(model):
    if model in ("shared", "free"):
        return model, (1 if model == "shared" else 0), PI_TIME, "center", "measured"
    prep = model.removeprefix("profile-")
    if model != "profile-" + prep or prep not in ("measured", "pulses"):
        raise ValueError(f"Unknown thermal case {model}")
    choice = json.loads(CALIBRATION.with_name("control_selection.json").read_text())[
        prep
    ]
    return "free", choice["correlation"], choice["spacing_us"], choice["clock"], prep


def carrier_case(model, steps=180):
    family, r, spacing, clock, prep = carrier_parameters(model)
    calibration = json.loads(CALIBRATION.read_text())
    widths = calibration[family]["width_MHz"]
    means = calibration["scan_offset_MHz"]
    if prep == "measured":
        rows = calibrated()
        density = [measured_input(rows, state) for state in STATES]
    raw = {}
    for route, active, seq in (("A", 1, A), ("B", 0, B)):
        m, v = conditional(widths, means, r, active)
        grid = [0.0] if v == 0 else [-7 + 14 * k / steps for k in range(steps + 1)]
        total = [0.0] * 5
        weights = [exp(-z * z / 2) for z in grid]
        for z, weight in zip(grid, weights):
            d = m + sqrt(v) * z
            levels = (0, d, d) if active == 1 else (0, 0, d)
            if prep == "pulses":
                for k, s in enumerate(STATES):
                    state = pulse([1, 0, 0], levels, PREP[s] + seq, spacing, clock)
                    total[k] += weight * (
                        abs(state[active]) ** 2 - abs(state[active + 1]) ** 2
                    )
                continue
            columns = [
                pulse([int(i == j) for i in range(3)], levels, seq, spacing, clock)
                for j in range(3)
            ]

            def pop(i, rho):
                return sum(
                    columns[j][i] * rho[j][k] * columns[k][i].conjugate()
                    for j in range(3)
                    for k in range(3)
                ).real

            for k, rho in enumerate(density):
                total[k] += weight * (pop(active, rho) - pop(active + 1, rho))
        raw[route] = [v / sum(weights) for v in total]
    return raw
