"""A pulse from a material source, an inserted side-coupled mirror and a material readout."""

import argparse
import csv
from functools import lru_cache
from pathlib import Path

import numpy as np
from numpy.linalg import solve

from gravity.spherical_collapse.collapse import TICKS
from gravity.spherical_collapse.exterior.clouds import MIRROR, STATION
from gravity.spherical_collapse.falling_exchange.clocks import converted_echo

from .guide import projected_green, shell_counts

M, D = float(MIRROR), float(STATION)
CLOCK = float(TICKS) * np.sqrt(1 - 1 / D)


def _wire(n, mirror, detector, mirror_width, port_width):
    if (
        n < 16
        or mirror not in ("point", "matched", "equal")
        or detector not in ("ordinary", "fast", "even-inward")
    ):
        raise ValueError("Use an exterior section and named material electrodes.")
    h = (D - M) / n
    r = M + (np.arange(n + 18) - 8.5) * h
    # m,m+1 straddle the mirror. The emitting and receiving electrodes straddle D-2h and D+2h.
    m, s, d = 8, 8 + n - 2, 8 + n + 2
    wires = {sign: np.zeros((len(r), 3)) for sign in (-1, 1)}

    def connect(sign, node, column, parity, coupling):
        if parity == 0:
            wires[sign][node, column] = coupling
        else:
            wires[sign][node : node + 2, column] = (
                coupling * np.array([1, parity]) / np.sqrt(2)
            )

    def gain(sign, radius, width):
        return np.sqrt(width * abs(sign - 1 / np.sqrt(radius)) / (2 * h))

    connect(-1, s, 0, 1, gain(-1, D - 2 * h, port_width))
    sign = 1 if detector == "ordinary" else -1
    connect(
        sign, d, 1, -1 if detector == "fast" else 1, gain(sign, D + 2 * h, port_width)
    )
    if mirror == "point":
        connect(-1, m, 2, 0, gain(-1, r[m], mirror_width))
    else:
        # Equal bare electrodes or two couplings matched to the local group velocities.
        for sign in (-1, 1):
            g = (
                gain(sign, M, mirror_width / 2)
                if mirror == "matched"
                else np.sqrt(mirror_width * (1 - 1 / M) / (4 * h))
            )
            connect(sign, m, 2, 1, g)
    return r, wires


def _scattering(w, r, wires, width, drift):
    self_energy = np.zeros((3, 3), complex)
    for sign, contacts in wires.items():
        if np.any(contacts):
            self_energy += projected_green(
                r, lambda x, rail=sign: rail - drift(x), w, contacts
            )
    inverse = np.diag([w + 0.5j * width, w + 0.5j * width, complex(w)]) - self_energy
    source = np.array([1.0, 0.0, 0.0])
    on = -1j * width * solve(inverse, source)[1]
    off = -1j * width * solve(inverse[:2, :2], source[:2])[1]
    return on, off


@lru_cache(maxsize=3)
def _pulse(step, cutoff):
    w = np.arange(-cutoff, cutoff + 0.1 * step, step)
    times = np.arange(-0.08, 0.801, 0.0005)
    # Unit-energy cos^4 input, zero outside a pulse of duration L.
    duration = 0.12
    x = w * duration / (2 * np.pi)
    f = (
        3 * np.sinc(x) / 8
        + (np.sinc(x - 1) + np.sinc(x + 1)) / 4
        + (np.sinc(x - 2) + np.sinc(x + 2)) / 16
    ) * np.sqrt(duration / (35 / 128))
    kernel = np.exp(-1j * times[:, None] * w) * f * step / (2 * np.pi)
    return w, times, kernel, float(f @ f * step / (2 * np.pi))


@lru_cache(maxsize=1)
def _flight():
    ordinary, fast = converted_echo(64)
    return {
        key: float((v.low + v.high) / 2) / CLOCK
        for key, v in (("fast", fast), ("ordinary", ordinary))
    }


def run_echo(
    n,
    mirror,
    detector,
    mirror_width=200,
    port_width=240,
    step=1.0,
    cutoff=280,
    slots=None,
):
    w, t, kernel, input_energy = _pulse(step, cutoff)
    register_bits = None
    if n is None:
        if (mirror, detector) not in (("point", "fast"), ("matched", "ordinary")):
            raise ValueError(
                "The matched long-wave transfer applies to a single selected return."
            )
        transfer = np.exp(1j * w * _flight()[detector]) / (
            (1 - 1j * w / port_width) ** 2 * (1 - 2j * w / mirror_width)
        )
        scattering = np.stack([transfer, np.zeros_like(w)], axis=1)
    else:
        r, wires = _wire(n, mirror, detector, mirror_width, port_width)
        if slots is None:

            def drift(x):
                return 1 / np.sqrt(x)
        else:
            first, capacity, counts = shell_counts(n, slots)
            register_bits = capacity.bit_length()
            occupied = np.sqrt([v / capacity for v in counts])

            def drift(x):
                return occupied[np.rint(10 * n * x).astype(int) - first]

        scattering = np.array([_scattering(f, r, wires, port_width, drift) for f in w])
    if np.max(abs(scattering)) > 1 + 1e-8:
        raise ArithmeticError("Measured inter-port power exceeds incident power.")
    on, off = (kernel @ scattering).T
    echo = abs(on - off) ** 2
    observed, background = abs(on) ** 2, abs(off) ** 2
    lo, hi = (0.065, 0.25) if detector != "ordinary" else (0.46, 0.74)
    mask = (t >= lo) & (t <= hi)
    peak = np.flatnonzero(mask)[np.argmax(echo[mask])]
    signal = np.trapz(echo[mask], t[mask])
    peak_time = t[peak]
    if signal and 0 < peak < len(t) - 1:
        left, mid, right = echo[peak - 1 : peak + 2]
        if mid > max(left, right):
            peak_time += (t[1] - t[0]) * (left - right) / (2 * (left - 2 * mid + right))
    centre = len(w) // 2
    transfer = scattering[:, 0] - scattering[:, 1]
    delay = (
        np.angle(transfer[centre + 1] / transfer[centre - 1]) / (2 * step)
        if abs(transfer[centre]) ** 2 > 1e-8
        else None
    )
    return {
        "cells_between_stations": n if n else "long_wave",
        "mirror": mirror,
        "receiver": detector,
        "mirror_width": mirror_width,
        "port_width": port_width,
        "omega_step": step,
        "omega_cutoff": cutoff,
        "peak_ticks": peak_time * CLOCK if signal else None,
        "centroid_ticks": np.trapz(t[mask] * echo[mask], t[mask]) / signal * CLOCK
        if signal
        else None,
        "carrier_group_delay_ticks": None if delay is None else delay * CLOCK,
        "echo_energy": signal,
        "on_gate_energy": np.trapz(observed[mask], t[mask]),
        "off_gate_energy": np.trapz(background[mask], t[mask]),
        "input_band_energy": input_energy,
        "carrier_on_power": abs(scattering[centre, 0]) ** 2,
        "carrier_off_power": abs(scattering[centre, 1]) ** 2,
        "load_slots": slots if slots is not None else "smooth",
        "capacity_bit_length": register_bits,
    }, (t * CLOCK, observed, background, echo)


def reproduce(out):
    out.mkdir(parents=True, exist_ok=True)
    with (
        (out / "echoes.csv").open("w", newline="") as fp,
        (out / "waveforms.csv").open("w", newline="") as wf,
    ):
        table = None
        wave = csv.writer(wf)
        wave.writerow(
            [
                "cells_between_stations",
                "load_slots",
                "mirror",
                "receiver",
                "station_tick",
                "power_on",
                "power_off",
                "power_of_field_difference",
            ]
        )
        for n in (128, 256, 512, 1024, 2048, None):
            cases = [
                (m, d, 200, 1.0, 280)
                for m in ("point", "matched", "equal")
                for d in ("ordinary", "fast")
            ]
            if n == 512:
                cases += [("point", "even-inward", 200, 1.0, 280)]
                cases += [
                    (m, d, width, 0.5, 350)
                    for m, d in (("point", "fast"), ("matched", "ordinary"))
                    for width in (100, 200, 400)
                ]
            if n not in (128, 256, 512):
                cases = [
                    ("point", "fast", 200, 0.5, 350),
                    ("matched", "ordinary", 200, 0.5, 350),
                ]
            protocols = [(*c, None) for c in cases]
            if n in (512, 2048):
                protocols.extend(
                    (m, d, 200, 0.5, 350, slots)
                    for m, d in (("point", "fast"), ("matched", "ordinary"))
                    for slots in (4096, "exact")
                )
            for m, d, width, step, cutoff, slots in protocols:
                row, trace = run_echo(
                    n, m, d, width, step=step, cutoff=cutoff, slots=slots
                )
                if table is None:
                    table = csv.DictWriter(fp, fieldnames=row)
                    table.writeheader()
                table.writerow(row)
                if (n == 512 and step == 1) or (n == 2048 and slots in (4096, "exact")):
                    wave.writerows(
                        (n, row["load_slots"], m, d, *[f"{v:.12g}" for v in sample])
                        for sample in zip(*trace, strict=True)
                    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", required=True, type=Path)
    reproduce(p.parse_args().out)
