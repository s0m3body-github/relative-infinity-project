"""Coulomb binding in a static patch and the independent curvature of a moving atom."""

from fractions import Fraction as F

from gravity.quantum_exchange.hydrogen_source.atom import (
    derivative,
    moment,
    radial,
    virial_energies,
)


def boosts():
    rows = []
    for level, name in [((1, 0), "1s"), ((2, 0), "2s"), ((2, 1), "2p0")]:
        n, angular_momentum = level
        kinetic, potential = virial_energies(level)
        if angular_momentum == 0:
            pzz = 2 * kinetic / 3
            vzz = potential / 3
        else:
            r, norm = radial(level)
            dr = derivative(r, n)
            decay = F(2, n)
            pzz = (
                3
                * norm
                * (
                    moment(dr, dr, 2, decay) / 5
                    + F(4, 15) * moment(r, dr, 1, decay)
                    + F(8, 15) * moment(r, r, 0, decay)
                )
            )
            vzz = F(3, 5) * potential
        for axis, pij, vij in (
            ("z", pzz, vzz),
            ("x", (2 * kinetic - pzz) / 2, (potential - vzz) / 2),
        ):
            kinetic_only = kinetic + pij
            exchange = potential + vij
            rows.append(
                {
                    "orbital": name,
                    "boost_axis": axis,
                    "binding_energy": kinetic + potential,
                    "directional_kinetic_stress": pij,
                    "directional_field_stress": vij,
                    "stress": pij + vij,
                    "kinetic_only": kinetic_only,
                    "transverse_exchange": exchange,
                    "moving_energy": kinetic_only + exchange,
                    "passive_energy": -kinetic,
                }
            )
    return rows


def short_range(level, length):
    """Expectation of exp(-r/length) in reduced Bohr units."""
    n, _ = level
    r, norm = radial(level)
    return norm * moment(r, r, 2, F(2, n) + 1 / length)


def dilation():
    n = F(13, 15)
    z = F(6, 5)
    t, v = virial_energies((1, 0))

    def relative_energy(impedance):
        scale = n * impedance
        return (scale**2 * t / n + impedance * scale * v) / (t + v)

    return {
        "lapse": n,
        "balanced_ratio": relative_energy(1),
        "modified_ratio": relative_energy(z),
        "unchanged_light_product": z * (1 / z),
        "subtracted_contact_at_separation": F((1**2 + (-1) ** 2) - 2, 2),
        "contact_1s": short_range((1, 0), F(1, 4)),
        "contact_2s": short_range((2, 0), F(1, 4)),
        "contact_2p": short_range((2, 1), F(1, 4)),
    }
