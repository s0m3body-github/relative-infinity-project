"""Standard driven circuit QED, Bloch master equation and output photon flux (Eq. 6)."""

from functools import lru_cache
from math import pi

from .apparatus import CAL, readout


@lru_cache(maxsize=2048)
def predict(angle_pi, steps=512, apparatus=CAL):
    """Integrate the unnormalized joint excess-count moment and qubit state by RK4."""
    angle = float(angle_pi) * pi
    up = apparatus.relaxation_rate * apparatus.bath_excited
    down = apparatus.relaxation_rate - up
    transverse = apparatus.relaxation_rate / 2 + apparatus.dephasing_rate
    dt = apparatus.pulse_us / steps

    def derivative(y, omega):
        g, k, e, zg, zk, ze = y
        de = omega * k + up * g - down * e
        dze = omega * zk + up * zg - down * ze
        # Flux insertion B(rho) in the measured line, after subtracting incident flux.
        return (
            -de,
            omega * (g - e) / 2 - transverse * k,
            de,
            -dze + apparatus.line_rate * e - omega * k,
            omega * (zg - ze) / 2 - transverse * zk - omega * e / 2,
            dze,
        )

    y = [1 - apparatus.initial_excited, 0.0, apparatus.initial_excited, 0.0, 0.0, 0.0]
    for i in range(steps):
        t = i * dt
        mid = apparatus.omega(t + dt / 2, angle)
        a = derivative(y, apparatus.omega(t, angle))
        b = derivative([v + dt * s / 2 for v, s in zip(y, a)], mid)
        c = derivative([v + dt * s / 2 for v, s in zip(y, b)], mid)
        d = derivative(
            [v + dt * s for v, s in zip(y, c)], apparatus.omega(t + dt, angle)
        )
        y = [
            v + dt * (w + 2 * x + 2 * z + k) / 6 for v, w, x, z, k in zip(y, a, b, c, d)
        ]
    return readout(y[:3], y[3:], apparatus)
