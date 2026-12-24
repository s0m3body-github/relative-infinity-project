"""Reproduce the smooth history with finite, energy-conserving local contacts."""

import json
from math import exp, expm1, sqrt

from . import dynamics, records


def contact_balance(count, inertia, p0, p1, m0, m1):
    """Signed change in particle rest energy and field kinetic energy at fixed volume."""
    return count * (m1 - m0) + (p1 - p0) * (p1 + p0) / (2 * inertia)


def expansion_work(p, volume0, volume1):
    return p * p * (volume1 - volume0) / (2 * volume0 * volume1)


def propagate(beta, model, initial_log_mass, vacuum, start, steps):
    """Keep the momentum through expansion and exchange work at the middle volume."""
    radiation, matter, electrons = model.radiation, model.matter, model.electrons
    coupling = sqrt(3) * beta
    log_mass, p, work = initial_log_mass, 0.0, 0.0
    points = [dynamics.Point(start, log_mass, 0.0, 0.0, 0.0)]
    step = -start / steps

    def hubble(a, q, momentum):
        volume = a**3
        return sqrt(
            radiation / a**4
            + (matter + electrons * (q - 1)) / volume
            + momentum**2 / (2 * volume**2)
            + vacuum
        )

    for i in range(steps):
        n = start + i * step
        a = exp(n + step / 2)
        volume = a**3
        v0, v1 = exp(3 * n), exp(3 * (n + step))
        q = exp(log_mass)
        dt = step / hubble(a, q, p)
        drift = dt * coupling * p / volume
        impulse = dt**2 * coupling**2 * electrons * q / (2 * volume)
        # The exponential secant is positive and increasing. On the falling
        # branch its value lies in (0,1], which brackets the unique contact.
        lo, hi = drift - impulse, drift
        for _ in range(44):
            change = (lo + hi) / 2
            secant = expm1(change) / change if change else 1.0
            if change + impulse * secant > drift:
                hi = change
            else:
                lo = change
        change = (hi + lo) / 2
        secant = expm1(change) / change if change else 1.0
        next_p = p - dt * coupling * electrons * q * secant
        work += expansion_work(p, v0, volume) + expansion_work(next_p, volume, v1)
        log_mass += change
        p = next_p
        end_hubble = hubble(exp(n + step), exp(log_mass), p)
        points.append(
            dynamics.Point(
                n + step,
                log_mass,
                sqrt(3) * p / (v1 * end_hubble),
                p * p / (2 * v1 * electrons),
                work / electrons,
            )
        )
    return points


def compare():
    fitted = json.loads((records.HERE / "forecast.json").read_text())["high_rate"]
    model, beta = dynamics.Background(), fitted["beta"]
    ref = dynamics.history(beta, model, steps=2048)
    vacuum = 1 - model.matter - model.radiation - ref[-1].velocity ** 2 / 6
    target = (
        dynamics.at_redshift(ref, dynamics.ABSORBER_Z, beta).log_mass - ref[-1].log_mass
    )
    checks = []
    for steps in (256, 1024, 4096):
        points = propagate(beta, model, ref[0].log_mass, vacuum, ref[0].log_a, steps)
        absorber = dynamics.at_redshift(points, dynamics.ABSORBER_Z, beta)
        checks.append(
            {
                "steps": steps,
                "present_log_mass": points[-1].log_mass,
                "absorber_difference": abs(
                    absorber.log_mass - points[-1].log_mass - target
                ),
                "max_ledger_error": dynamics.ledger_error(points),
            }
        )
    return checks


if __name__ == "__main__":
    print(json.dumps(compare(), indent=2))
