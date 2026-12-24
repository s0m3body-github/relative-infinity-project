"""Finite electric flux, a primitive closed current and an invisible density contact."""

from fractions import Fraction as F


def statics(separation):
    """Solve the zero-mean Poisson equation on a periodic 2 by 2 by 2 cube."""
    density = [int(x == 0) - int(x == separation) for x in range(8)]
    potential = [F(0)] * 8

    def character(k, x):
        return (-1) ** ((k & x).bit_count())

    for k in range(1, 8):
        rho = sum(v * character(k, x) for x, v in enumerate(density))
        eigenvalue = 4 * k.bit_count()
        for x in range(8):
            potential[x] += F(rho * character(k, x), 8 * eigenvalue)
    field = {
        (x, d): potential[x] - potential[x ^ d] for x in range(8) for d in (1, 2, 4)
    }
    for x, rho in enumerate(density):
        assert sum(field[x, d] - field[x ^ d, d] for d in (1, 2, 4)) == rho
    energy = sum(v * v for v in field.values()) / 2
    assert energy == sum(q * v for q, v in zip(density, potential, strict=True)) / 2
    return energy, F(sum(q * q for q in density), 2)


def loop_test():
    # A closed square carries the same integer circulation on each of its four sides.
    edge = 3
    dimension = 2 * edge + 1
    strength = F(5, 4)
    flux = list(range(-edge, edge + 1))

    def energy(psi, magnetic):
        electric = sum(
            2 * strength * n * n * a * a for n, a in zip(flux, psi, strict=True)
        )
        magnetic_cost = F(magnetic, 2) * sum(
            (v - psi[i - 1]) ** 2 for i, v in enumerate(psi)
        )
        return electric + magnetic_cost

    def probe(psi, magnetic):
        norm = sum(a * a for a in psi)
        return (
            energy(psi[1:] + psi[:1], magnetic)
            + energy(psi[-1:] + psi[:-1], magnetic)
            - 2 * energy(psi, magnetic)
        ) / norm

    interior = [0, 1, -2, 3, 1, 0, 0]
    boundary = [1, 1, -2, 3, 1, 0, -1]
    edge_probability = F(
        boundary[0] ** 2 + boundary[-1] ** 2, sum(v * v for v in boundary)
    )
    nearest, separated_contact = statics(1)
    diagonal, _ = statics(7)
    _, coincident_contact = statics(0)
    # A closed shift never changes the endpoint density, even when Gauss is modulo dimension.
    contact = F(1, 7) * separated_contact * sum(v * v for v in interior)
    closed_work = (
        energy(interior[1:] + interior[:1], 2)
        + contact
        + energy(interior[-1:] + interior[:-1], 2)
        + contact
        - 2 * (energy(interior, 2) + contact)
    )
    closed_work /= sum(v * v for v in interior)
    return {
        "electric_strength": strength,
        "interior_sum": probe(interior, 2),
        "edge_probability": edge_probability,
        "edge_sum": probe(boundary, 2),
        "boundary_error_after_correction": probe(boundary, 2)
        - 4 * strength * (1 - dimension * edge_probability / 2),
        "magnetic_contribution": probe(interior, 2) - probe(interior, 0),
        "contact_loop_change": closed_work - probe(interior, 2),
        "nearest_energy": nearest,
        "diagonal_energy": diagonal,
        "contact_binding_change": coincident_contact - separated_contact,
        "reflected_power": ((2 * strength - strength) / (2 * strength + strength)) ** 2,
    }
