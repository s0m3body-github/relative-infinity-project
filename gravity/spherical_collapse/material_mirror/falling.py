"""A clocked moving transition, an intact exterior guide and a continuously monitored receiver."""

import argparse
import csv
from functools import lru_cache
from math import ceil, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import simpson, solve_ivp
from scipy.sparse import coo_matrix
from scipy.sparse.linalg import expm_multiply

from gravity.spherical_collapse.collapse import DETECTOR
from gravity.spherical_collapse.falling_exchange.clocks import ClockGrid
from gravity.spherical_collapse.falling_exchange.receiver import SLOTS


@lru_cache(maxsize=1)
def _clock():
    return ClockGrid(384)


def _electrodes(name, weights=None):
    if weights is not None:
        profile = np.asarray(weights, dtype=float)
        if (
            profile.ndim != 1
            or not profile.size
            or not np.isfinite(profile).all()
            or not np.any(profile)
        ):
            raise ValueError(
                "Supply finite matrix elements for at least one active electrode."
            )
        return profile
    if name == "point":
        return np.ones(1)
    if name not in ("even", "odd"):
        raise ValueError("Select point, even or odd electrodes.")
    return np.array([1.0, 1.0 if name == "even" else -1.0]) / sqrt(2)


def moving_pulse(
    density,
    tick,
    launch,
    receiver,
    layout,
    *,
    width=4.0,
    gate_fraction=0.125,
    sample_step=0.125,
    window=140.0,
    proper_frequency=0.0,
    source_profile=None,
    receiver_profile=None,
):
    if (
        density < 4
        or layout not in ("bulk", "terminal")
        or min(width, gate_fraction, sample_step) <= 0
        or window <= 4
        or proper_frequency < 0
    ):
        raise ValueError("Use a resolved exterior, positive rates and a late readout.")
    radius = _clock().pulse(tick).radius
    r0 = float((radius.low + radius.high) / 2)
    first = ceil(1e6 * radius.high) / 1e6
    detector = ceil((DETECTOR - first) * density)
    h = (DETECTOR - first) / detector
    nodes = detector + 1 + (ceil(80 / h) if layout == "bulk" else 0)
    source_weights = _electrodes(launch, source_profile)
    if first + (len(source_weights) - 1) * h >= 1:
        raise ValueError(
            "Every active emission site must lie below one Schwarzschild radius."
        )
    read_weights = _electrodes(receiver, receiver_profile)
    if len(read_weights) > detector + 1:
        raise ValueError("The receiver must fit in the exposed guide.")
    indices = np.arange(detector + 1 - len(read_weights), detector + 1)
    mid = first + (np.arange(nodes - 1) + 0.5) * h
    speed = -1 - np.sqrt(np.rint(SLOTS / mid) / SLOTS)
    bond = speed / (2 * h)
    # Field amplitudes are -i times these coordinates. All entries stay real at zero detuning.
    left = np.arange(nodes - 1)
    g = sqrt(width * (1 + 1 / sqrt(DETECTOR)) / (2 * h))
    inner, far = abs(speed[0]) / h, abs(speed[-1]) / h if layout == "bulk" else 0.0
    row = np.r_[
        left + 1, left, indices, np.full(len(indices), nodes), 0, nodes - 1, nodes
    ]
    col = np.r_[
        left, left + 1, np.full(len(indices), nodes), indices, 0, nodes - 1, nodes
    ]
    values = np.r_[
        bond,
        -bond,
        g * read_weights,
        -g * read_weights,
        -inner / 2,
        -far / 2,
        -width / 2,
    ]
    a = coo_matrix((values, (row, col)), shape=(nodes + 1, nodes + 1)).tocsr()

    duration = h * gate_fraction
    source_gain = pi / (2 * duration)
    omega = 2 * pi * proper_frequency
    guide_frequency = omega * sqrt(1 - 1 / DETECTOR)

    # Use the same ingoing positive-rest-energy ray as the massive two-rail clock.
    # Its motion and elapsed network time determine when the two local electrodes disconnect.
    def gate(_, state):
        radius, emitter = state[nodes + 1 : nodes + 3]
        u = 1 / sqrt(radius.real)
        inward = sqrt(1 / radius.real - 0.1)
        momentum = 0.1 / (u * sqrt(0.9) + inward)
        lorentz = sqrt(1 + momentum**2)
        guide = state[: nodes + 1]
        derivative = lorentz * (a @ guide)
        derivative[: len(source_weights)] += source_gain * source_weights * emitter
        de = -source_gain * (source_weights @ guide[: len(source_weights)])
        if omega:
            de -= 1j * (omega - guide_frequency * lorentz) * emitter
        return np.r_[
            derivative,
            -inward,
            de,
            lorentz,
            lorentz
            * np.array(
                [
                    inner * abs(guide[0]) ** 2,
                    far * abs(guide[nodes - 1]) ** 2,
                    width * abs(guide[nodes]) ** 2,
                ]
            ),
        ]

    # Last coordinates of the unitary gate are radius, emitter, T, and three integrated drains.
    initial = np.zeros(nodes + 7, dtype=complex if omega else float)
    initial[nodes + 1 : nodes + 3] = r0, 1.0
    trajectory = solve_ivp(
        gate, (0, duration), initial, method="DOP853", rtol=2e-10, atol=2e-13
    )
    if not trajectory.success:
        raise ArithmeticError(trajectory.message)
    end = trajectory.y[:, -1]
    r1, emitter, elapsed = end[nodes + 1].real, end[nodes + 2], end[nodes + 3].real
    if r0 - r1 >= h / 2:
        raise ValueError("The chosen pulse leaves the assumed spatial contact window.")
    field, drains = end[: nodes + 1], end[-3:].real.copy()
    # Resolve the initial boundary transient before the long travel to the outer receiver.
    for stop, max_step in (
        (0.5, min(sample_step, h / 16)),
        (4, min(sample_step, h / 4)),
        (window, min(h / 3, sample_step)),
    ):
        count = 2 * ceil((stop - elapsed) / (2 * max_step))
        dt = (stop - elapsed) / count
        for offset in range(0, count, 384):
            intervals = min(384, count - offset)
            segment = expm_multiply(
                a,
                field,
                start=0,
                stop=intervals * dt,
                num=intervals + 1,
                traceA=a.diagonal().sum(),
            )
            powers = abs(segment[:, [0, nodes - 1, nodes]]) ** 2 * np.array(
                [inner, far, width]
            )
            drains += simpson(powers, dx=dt, axis=0)
            field = segment[-1].copy()
        elapsed = stop
    remaining = float(np.vdot(field, field).real)
    return {
        "source_tick": tick,
        "cells_per_Rs": density,
        "spacing": h,
        "launch": launch,
        "receiver": receiver,
        "layout": layout,
        "detector_width": width,
        "proper_gate": duration,
        "gate_fraction": gate_fraction,
        "sample_step": sample_step,
        "radius_at_emission": r0,
        "outermost_emitting_site": first + (len(source_weights) - 1) * h,
        "radius_after_gate": r1,
        "network_gate": end[nodes + 3].real,
        "network_deadline": window,
        "detection_probability": drains[2],
        "inner_loss": drains[0],
        "far_loss": drains[1],
        "residual_field_and_detector": remaining,
        "residual_emitter": abs(emitter) ** 2,
        "norm_balance": sum(drains) + remaining + abs(emitter) ** 2,
        "proper_frequency": proper_frequency,
        "detuning_phase_radians": omega * duration
        - guide_frequency * end[nodes + 3].real,
    }


def reproduce(path):
    with path.open("w", newline="") as fp:
        table = None
        cases = [
            (n, 197000, s, d, layout, 4.0, 0.125, 0.125)
            for n in (8, 16)
            for s in ("point", "even", "odd")
            for d in ("even", "odd")
            for layout in ("bulk", "terminal")
        ]
        cases += [
            (16, 196000, "point", "odd", "bulk", 4.0, 0.125, 0.125),
            (16, 197000, "point", "odd", "bulk", 4.0, 0.125, 0.01),
            (16, 197000, "point", "odd", "bulk", 2.0, 0.125, 0.125),
            (16, 197000, "point", "odd", "bulk", 8.0, 0.125, 0.125),
            (32, 197000, "point", "odd", "bulk", 4.0, 0.25, 0.125),
            (32, 197000, "even", "even", "bulk", 4.0, 0.25, 0.125),
        ]
        protocols = [(c, 0.0) for c in cases]
        protocols.extend(
            ((n, tick, "point", "odd", "bulk", 4.0, 0.125, 0.125), 4000.0)
            for n, tick in ((8, 197000), (16, 196000), (16, 197000))
        )
        protocols.append(
            ((16, 197000, "even", "even", "bulk", 4.0, 0.125, 0.125), 4000.0)
        )
        for (n, tick, s, d, layout, width, fraction, step), freq in protocols:
            row = moving_pulse(
                n,
                tick,
                s,
                d,
                layout,
                width=width,
                gate_fraction=fraction,
                sample_step=step,
                proper_frequency=freq,
            )
            if abs(row["norm_balance"] - 1) > 0.0005:
                raise ArithmeticError(
                    "The emitted, detected, returned and stored excitation must balance."
                )
            if table is None:
                table = csv.DictWriter(fp, fieldnames=row)
                table.writeheader()
            table.writerow(row)
            fp.flush()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    reproduce(p.parse_args().out)
