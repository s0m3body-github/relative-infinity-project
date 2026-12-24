"""Finite two-impulse control for the target angular channels omitted in hydrogen."""

import argparse
from pathlib import Path
from flint import arb, ctx
from .enclosure import outward
from .reproduce import observations, save
from .. import readout


def tails(q2, maximum):
    """Probabilities at target angular momentum l > L, for each L=0..maximum."""
    if maximum < 0:
        raise ValueError("The angular cutoff must be nonnegative")
    if q2 == 0:
        return [arb(0)] * (maximum + 1)
    if not q2 > 0:
        raise ValueError("Supply a resolved positive squared momentum")
    t = q2 / 2
    z = 1 + 1 / t
    # Q_0(z) and its derivative generate the Legendre expansion of (z-x)^-2.
    previous, current = arb(0), ((z + 1) / (z - 1)).log() / 2
    dprevious, derivative = arb(0), -1 / (z * z - 1)
    remaining = arb(1)
    result = []
    for l in range(maximum + 1):
        remaining += (2 * l + 1) * derivative / (t * t)
        result.append(remaining)
        next_q = ((2 * l + 1) * z * current - l * previous) / (l + 1) - int(l == 0)
        next_d = ((2 * l + 1) * (current + z * derivative) - l * dprevious) / (l + 1)
        previous, current = current, next_q
        dprevious, derivative = derivative, next_d
    return result


def return_bound(q2, p):
    """Maximum duration in atomic units and lower bound on full minus projected return."""
    if not (q2 > 0 and p > 0 and p < 1):
        raise ValueError(
            "A nonzero kick and a resolved omitted mass in (0,1) are required"
        )
    moment = q2 / 3 + q2**2 / 4
    return (p / moment).sqrt(), p * (1 - 3 * p / 4)


def results():
    with ctx.workprec(320):
        for row in observations():
            energy, angle = int(row["energy_eV"]), int(row["angle_deg"])
            ki = (2 * arb(energy) / arb(readout.HARTREE_EV)).sqrt()
            kf = (ki**2 - arb(3) / 4).sqrt()
            q2 = (ki - kf) ** 2 + 4 * ki * kf * (arb(angle) * arb.pi() / 360).sin() ** 2
            tail = tails(q2, 36)
            limit = arb(1) / 1000
            cutoff = next(l for l, p in enumerate(tail) if p < limit)
            assert cutoff > 0 and tail[cutoff - 1] > limit
            for l in (2, 3, 15):
                p = tail[l]
                t, delta = return_bound(q2, p)
                yield dict(
                    energy_eV=energy,
                    angle_deg=angle,
                    target_lmax=l,
                    momentum_au=float(q2.sqrt()),
                    omitted_lower=outward(p, False),
                    omitted_upper=outward(p, True),
                    exact_zero_delay_loss=float(2 * p - p**2),
                    delay_au_lower=outward(t, False),
                    return_probability_gap_lower=outward(delta, False),
                    smallest_lmax_for_0p001=cutoff,
                )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    save(args.output, results())
