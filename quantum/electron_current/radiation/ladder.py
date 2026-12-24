"""Gauge the individual bonds of a two-row charged lattice; project only after variation."""

import numpy as np

from .current import orbital


def radial_diagonal(phi):
    return (np.r_[0.0, phi[:-1]] + np.r_[phi[1:], 0.0]) / phi


def sidebands(degree, contrast):
    """Resolve the unitary staggered phase kick in the full radial spectrum."""
    phi = np.sqrt(np.asarray(orbital(degree, contrast), dtype=float))
    hopping = np.diag(-np.ones(degree), 1)
    energy, states = np.linalg.eigh(np.diag(radial_diagonal(phi)) + hopping + hopping.T)
    kicked = (-1.0) ** np.arange(degree + 1) * phi
    weighted_sum = 4 * phi[:-1] @ phi[1:]
    return [
        {
            "level": i,
            "energy_in_hopping": e - energy[0],
            "strength": (kicked @ state) ** 2,
            "expected_energy_weighted_sum": weighted_sum,
        }
        for i, (e, state) in enumerate(zip(energy, states.T, strict=True))
    ]


def audit(degree, contrast):
    p = np.asarray(orbital(degree, contrast), dtype=float)
    phi = np.sqrt(p)
    n = len(p)
    # A local, real potential makes phi the strictly positive radial ground orbital.
    radial_potential = radial_diagonal(phi)
    bonds = [(j, j + 1, 1.0) for j in range(n - 1)] + [
        (j + n, j + 1 + n, 1.0) for j in range(n - 1)
    ]
    bonds.extend((j, j + n, 0.5) for j in range(n))

    def hamiltonian(theta):
        h = np.diag(np.tile(radial_potential, 2)).astype(complex)
        for (i, j, t), a in zip(bonds, theta, strict=True):
            h[j, i] = -t * np.exp(1j * a)
            h[i, j] = h[j, i].conjugate()
        return h

    def currents(left, right, theta):
        # J=-dH/dtheta in units of charge / hbar, oriented i -> j.
        return np.array(
            [
                1j
                * t
                * (
                    left[j].conjugate() * np.exp(1j * a) * right[i]
                    - left[i].conjugate() * np.exp(-1j * a) * right[j]
                )
                for (i, j, t), a in zip(bonds, theta, strict=True)
            ]
        )

    zero = np.zeros(len(bonds))
    g, e = np.r_[phi, phi] / np.sqrt(2), np.r_[phi, -phi] / np.sqrt(2)
    h = hamiltonian(zero)
    transition = currents(g, e, zero)
    div = np.zeros(2 * n, complex)
    for (i, j, _), v in zip(bonds, transition, strict=True):
        div[i] -= v
        div[j] += v
    rng = np.random.default_rng(16)
    theta = rng.uniform(-2, 2, len(bonds))
    chi = rng.uniform(-3, 3, 2 * n)
    z = np.exp(1j * chi)
    gauged = theta + [chi[j] - chi[i] for i, j, _ in bonds]
    weights = rng.normal(size=len(bonds))
    delta = 1e-5
    derivative = (
        hamiltonian(theta + delta * weights) - hamiltonian(theta - delta * weights)
    ) / (2 * delta)
    return {
        "gauge_error": float(
            np.max(
                abs(hamiltonian(gauged) - z[:, None] * hamiltonian(theta) * z.conj())
            )
        ),
        "continuity_error": float(np.max(abs(div + 1j * g * e))),
        "eigen_error": max(
            np.linalg.norm(h @ g + 0.5 * g), np.linalg.norm(h @ e - 0.5 * e)
        ),
        "phase_derivative_error": abs(
            g @ derivative @ e + weights @ currents(g, e, theta)
        ),
        "transverse_error": max(
            np.max(abs(transition[:-n])), np.max(abs(transition[-n:] / (0.5j) - p))
        ),
    }
