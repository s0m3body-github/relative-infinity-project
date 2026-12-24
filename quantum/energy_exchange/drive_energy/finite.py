"""Finite pulse bins. The outgoing photon count follows from the exchange amplitudes."""

from fractions import Fraction
from functools import lru_cache
from math import ceil, exp, fsum, pi, sqrt

from simulator.local import rotation
from simulator.protocols import rung_rate_ratio

from .apparatus import CAL, readout


@lru_cache(maxsize=8192)
def bond(n, rate_step):
    if n == 0:
        return 1.0, 0.0
    # simulator.local.exchange uses rotation(population_cycles/2). An amplitude
    # angle sqrt(rate*dt*n) is specified here in turns; change the phase of |e>
    # to write both amplitudes as real numbers.
    one_turns = Fraction.from_float(sqrt(rate_step) / (2 * pi))
    c, s = rotation(one_turns * rung_rate_ratio(n), bits=40)
    return float(c), float(s)


def bin_maps(mu, rate_step):
    """Qubit channel and centered outgoing number moment after tracing one coherent bin."""
    cutoff = ceil(mu + 16 * sqrt(mu + 1) + 32)
    amplitudes = [exp(-mu / 2)]
    for n in range(1, cutoff + 1):
        amplitudes.append(amplitudes[-1] * sqrt(mu / n))
    total = sqrt(fsum(u * u for u in amplitudes))
    if total == 0:
        raise ValueError("Input pulse bin too bright; refine the time grid")
    amplitudes = [u / total for u in amplitudes] + [0.0, 0.0]
    channel, moment = [0.0] * 9, [0.0] * 9
    for n in range(cutoff + 2):
        c, s = bond(n, rate_step)
        c_next, s_next = bond(n + 1, rate_step)
        a = c * amplitudes[n]
        b = -s * amplitudes[n - 1] if n else 0.0
        c = s_next * amplitudes[n + 1]
        d = c_next * amplitudes[n]
        # K rho K^T in the real basis (rho_gg, rho_ge, rho_ee).
        block = (
            a * a,
            2 * a * b,
            b * b,
            a * c,
            a * d + b * c,
            b * d,
            c * c,
            2 * c * d,
            d * d,
        )
        for j, value in enumerate(block):
            channel[j] += value
            moment[j] += (n - mu) * value
    return channel, moment


def apply(m, v):
    g, k, e = v
    return (
        m[0] * g + m[1] * k + m[2] * e,
        m[3] * g + m[4] * k + m[5] * e,
        m[6] * g + m[7] * k + m[8] * e,
    )


def propagate(angle_pi, steps=256, apparatus=CAL, *, record_bin=None):
    """Return end state, pulse moment, and excitation gained from unmonitored channels."""
    if steps < 1 or angle_pi < 0:
        raise ValueError("Require a nonnegative pulse area and a positive bin count")
    dt = apparatus.pulse_us / steps
    # Radiative decay already follows from the explicit observed line.
    up = apparatus.bath_excited * apparatus.relaxation_rate
    down = (
        1 - apparatus.bath_excited
    ) * apparatus.relaxation_rate - apparatus.line_rate
    if down < 0 or up < 0:
        raise ValueError("Calibrated residual bath rates must be nonnegative")
    rate = down + up
    equilibrium = up / rate if rate else 0
    decay = exp(-rate * dt / 2)
    damp = exp(-(rate / 2 + apparatus.dephasing_rate) * dt / 2)

    def bath(state):
        g, k, e = state
        e_next = equilibrium * (g + e) * (1 - decay) + decay * e
        return g + e - e_next, damp * k, e_next

    rho = (1 - apparatus.initial_excited, 0.0, apparatus.initial_excited)
    z = (0.0, 0.0, 0.0)
    bath_gain = 0.0
    maps = {}
    for i in range(steps):
        omega = apparatus.omega((i + 0.5) * dt, float(angle_pi) * pi)
        mu = omega**2 * dt / (4 * apparatus.line_rate)
        if mu not in maps:
            maps[mu] = bin_maps(mu, apparatus.line_rate * dt)
        channel, moment = maps[mu]
        prior = bath(rho)
        bath_gain += prior[2] - rho[2]
        transmitted = apply(channel, prior)
        rho = bath(transmitted)
        bath_gain += rho[2] - transmitted[2]
        if record_bin is not None:
            record_bin(prior, channel, moment, bath, mu)
        carried = apply(channel, bath(z))
        emitted = apply(moment, prior)
        z = bath(tuple(a + b for a, b in zip(carried, emitted, strict=True)))
    return rho, z, bath_gain


@lru_cache(maxsize=2048)
def predict(angle_pi, steps=256, apparatus=CAL):
    rho, moment, _ = propagate(angle_pi, steps, apparatus)
    return readout(rho, moment, apparatus)
