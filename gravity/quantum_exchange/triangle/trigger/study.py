"""Reproduce the switch comparison at the existing physical readouts."""

import argparse
import csv
from fractions import Fraction
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from gravity.quantum_exchange.triangle.full_controller.dynamics import (
    Circuit,
    J,
    OMEGA,
    driven,
)
from .relational import COLUMN_NS, onset_ratio, onset_readings, terminal_bound

HERE = Path(__file__).resolve().parent


def pulse_links(length, rate):
    edges = np.arange(1, length + 1)
    return rate * np.sqrt(edges * (length + 1 - edges))


def switch_generator(circuit, rate, length=1):
    """First position is OFF. Crossing its first bond flips a local latch."""
    on = (circuit.matrix * circuit.radius).tocsr()
    links = pulse_links(length, rate)
    clock = diags((links, links), (-1, 1))
    off_projector = diags([1.0] + [0.0] * length)
    return (
        kron(clock, eye(on.shape[0]), format="csr")
        + kron(eye(length + 1), on, format="csr")
        - kron(off_projector, on - diags(on.diagonal()), format="csr")
    )


def switch_records(circuit, psi, rate, stop, steps, length=1):
    h = switch_generator(circuit, rate, length)
    start = np.zeros(h.shape[0], dtype=complex)
    start[: len(psi)] = psi
    energy0 = np.vdot(start, h @ start).real

    def record(state):
        weights = abs(state.reshape(length + 1, -1)) ** 2
        pop = np.bincount(circuit.site, weights.sum(axis=0), minlength=4)[1:]
        return (*pop, weights[1:].sum(), np.vdot(state, h @ state).real - energy0)

    out = [record(start)]
    dt = stop / steps
    # Keep only a short slice of the joint register/pulse state in memory.
    generator = -1j * h
    for first in range(0, steps, 24):
        size = min(24, steps - first)
        states = expm_multiply(generator, start, start=0, stop=size * dt, num=size + 1)
        out.extend(record(state) for state in states[1:])
        start = states[-1].copy()
    return np.array(out)


def driven_switch(times, phase, rate, common=0.0, length=1):
    """Prescribed real cosines with the same finite, coherent pulse as the circuit."""
    links = pulse_links(length, rate)[:, None]

    def rhs(t, state):
        block = state.reshape(length + 1, 3)
        change = np.zeros_like(block)
        change[1:] += links * block[:-1]
        change[:-1] += links * block[1:]
        carrier = 2 * np.exp(1j * OMEGA * t)
        a, b = carrier * np.cos(OMEGA * t - np.array([common, common - phase]))
        x, y, z = block[1:].T
        change[1:] += J * np.column_stack(
            (y + b.conjugate() * z, x + a.conjugate() * z, b * x + a * y)
        )
        return -1j * change.ravel()

    start = np.zeros(3 * (length + 1), dtype=complex)
    start[0] = 1
    sol = solve_ivp(
        rhs,
        (0, times[-1]),
        start,
        t_eval=times,
        method="DOP853",
        atol=4e-13,
        rtol=4e-12,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    prob = abs(sol.y.T.reshape(len(times), length + 1, 3)) ** 2
    return np.column_stack((prob.sum(axis=1), prob[:, 1:].sum(axis=(1, 2))))


def write(out, name, fields, rows):
    with (out / name).open("w") as f:
        writer = csv.writer(f, lineterminator="\n")
        writer.writerow(fields)
        writer.writerows(rows)


def replay(out):
    with (HERE.parent / "figure2.csv").open() as f:
        observed = {(int(r["phase"]), int(r["time_ns"])): r for r in csv.DictReader(f)}
    circuit = Circuit(24)
    rows = []
    times = np.array([0.0, 100.0, 200.0])
    for sign in (1, 0, -1):
        phase = sign * np.pi / 2
        psi = circuit.packet(phase, "locked")
        switched = switch_records(circuit, psi, J, 200, 2)
        standard_switch = driven_switch(times, phase, J)
        passed = switch_records(circuit, psi, J, 200, 2, length=16)
        std_passed = driven_switch(times, phase, J, length=16)
        # Same previously published preparation and finite propagator.
        opened = circuit.evolve(psi, 2, 100)[::50]
        standard_open = driven(times, phase)
        for i, t in ((1, 100), (2, 200)):
            ob = observed[sign, t]
            value = float(ob["contrast"])
            for name, fin, std in (
                ("open", opened[i], standard_open[i]),
                ("starts_off", switched[i], standard_switch[i]),
                ("passing_16", passed[i], std_passed[i]),
            ):
                d, s = fin[2] - fin[1], std[2] - std[1]
                active = name != "open"
                rows.append(
                    (
                        name,
                        sign,
                        t,
                        value,
                        ob["graphic_low"],
                        ob["graphic_high"],
                        d,
                        s,
                        d - value,
                        s - value,
                        d - s,
                        fin[3] if active else 1.0,
                        std[3] if active else 1.0,
                        fin[4] if active else "",
                        fin[:3].sum() - 1,
                    )
                )
    write(
        out,
        "contrasts.csv",
        (
            "switch",
            "phase_quarters",
            "ns",
            "observed",
            "graphic_low",
            "graphic_high",
            "finite",
            "standard",
            "finite_minus_observed",
            "standard_minus_observed",
            "finite_minus_standard",
            "finite_on_probability",
            "standard_on_probability",
            "finite_energy_change_over_hbar_per_ns",
            "finite_norm_error",
        ),
        rows,
    )


def onset(out):
    circuit = Circuit(24)
    phase = np.pi / 2
    psi = circuit.packet(phase, "locked")
    marks = onset_readings()
    last = max(marks)
    times = np.arange(last + 1) * float(COLUMN_NS)
    opened = circuit.evolve(psi, COLUMN_NS, last)
    switched = switch_records(circuit, psi, J, times[-1], last)
    passed = switch_records(circuit, psi, J, times[-1], last, length=16)
    refs = (
        driven(times, phase),
        driven_switch(times, phase, J),
        driven_switch(times, phase, J, length=16),
    )
    rows = []
    for k, pairs in sorted(marks.items()):
        for site, (observed, low, high) in pairs.items():
            for name, finite, ref in zip(
                ("open", "starts_off", "passing_16"), (opened, switched, passed), refs
            ):
                f, s = finite[k, site - 1], ref[k, site - 1]
                rows.append(
                    (
                        k,
                        float(times[k]),
                        site,
                        name,
                        float(observed),
                        float(low),
                        float(high),
                        f,
                        s,
                        f - float(observed),
                        s - float(observed),
                        f - s,
                        float(terminal_bound((k + Fraction(1, 2)) * COLUMN_NS)),
                    )
                )
    write(
        out,
        "early_marks.csv",
        (
            "column",
            "ns",
            "site",
            "switch",
            "observed",
            "graphic_low",
            "graphic_high",
            "finite",
            "standard",
            "finite_minus_observed",
            "standard_minus_observed",
            "finite_minus_standard",
            "upper_P2_plus_P3_with_half_column",
        ),
        rows,
    )
    ratios = []
    for n in (2, 12, 24, 128):
        for name, quarter in (
            ("tagged", 0),
            ("tagged", 1),
            ("uniform", 0),
            ("fixed", 0),
        ):
            c = onset_ratio(n, name, quarter)
            ratios.append((n, name, quarter, c, c / 4, float(c)))
    write(
        out,
        "onset.csv",
        (
            "n",
            "preparation",
            "B_phase_relative_to_reference_quarters",
            "P3_over_P2",
            "plus_port_probability",
            "decimal_ratio",
        ),
        ratios,
    )


def waveform(out):
    from gravity.quantum_exchange.triangle.full_controller.study import (
        data,
        ripple,
        WINDOWS,
        TIMES,
    )

    circuit = Circuit(24)
    phase = np.pi / 2
    psi = circuit.packet(phase, "locked")
    observed = data()[0]
    rows, residuals = [], []
    for name, length in (("open", 0), ("starts_off", 1), ("passing_16", 16)):
        if length:
            finite = switch_records(circuit, psi, J, TIMES[-1], len(TIMES) - 1, length)[
                :, :3
            ]
            ref = driven_switch(TIMES, phase, J, length=length)[:, :3]
        else:
            finite = circuit.evolve(psi, COLUMN_NS, len(TIMES) - 1)[:, :3]
            ref = driven(TIMES, phase)
        for observable, transform in (("population", lambda p: p), ("ripple", ripple)):
            y, f, s = map(transform, (observed, finite, ref))
            for window, mask in WINDOWS.items():
                rms = lambda a: np.sqrt(np.nanmean(a[mask] ** 2))
                rows.append(
                    (
                        name,
                        observable,
                        window,
                        np.isfinite(y[mask]).sum(),
                        rms(f - y),
                        rms(s - y),
                    )
                )
            for k, site in zip(*np.where(np.isfinite(y))):
                o, v, z = y[k, site], f[k, site], s[k, site]
                residuals.append(
                    (
                        name,
                        observable,
                        k,
                        TIMES[k],
                        site + 1,
                        o,
                        v,
                        z,
                        v - o,
                        z - o,
                        v - z,
                    )
                )
    write(
        out,
        "waveforms.csv",
        ("switch", "observable", "window", "count", "finite_rms", "standard_rms"),
        rows,
    )
    write(
        out,
        "waveform_residuals.csv",
        (
            "switch",
            "observable",
            "column",
            "ns",
            "site",
            "observed",
            "finite",
            "standard",
            "finite_minus_observed",
            "standard_minus_observed",
            "finite_minus_standard",
        ),
        residuals,
    )


def graphic_comparison(out):
    from gravity.quantum_exchange.triangle.full_controller.study import (
        data,
        ripple_bounds,
        WINDOWS,
    )

    _, low, high = data()
    bounds = {"population": (low, high), "ripple": ripple_bounds(low, high)}
    models = {}
    with (out / "waveform_residuals.csv").open() as source:
        for row in csv.DictReader(source):
            if row["switch"] in ("passing_16", "open"):
                key = row["switch"], row["observable"]
                if key not in models:
                    models[key] = np.full(low.shape, np.nan)
                models[key][int(row["column"]), int(row["site"]) - 1] = float(
                    row["finite"]
                )
    rows = []
    for name, (lo, hi) in bounds.items():
        f, g = models["passing_16", name], models["open", name]
        left = (f - g) * (f + g - 2 * lo)
        right = (f - g) * (f + g - 2 * hi)
        for window, mask in WINDOWS.items():
            rows.append(
                (
                    name,
                    window,
                    np.nanmean(np.minimum(left, right)[mask]),
                    np.nanmean(np.maximum(left, right)[mask]),
                )
            )
    write(
        out,
        "graphic_comparison.csv",
        (
            "observable",
            "window",
            "passing_minus_open_mse_low",
            "passing_minus_open_mse_high",
        ),
        rows,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("build/triangle-trigger"))
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    replay(out)
    onset(out)
    waveform(out)
    graphic_comparison(out)


if __name__ == "__main__":
    main()
