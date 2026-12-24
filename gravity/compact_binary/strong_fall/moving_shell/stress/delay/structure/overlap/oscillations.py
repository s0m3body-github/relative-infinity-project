"""Finite, compressible, self-gravitating quadrupole response of a radial interior."""

from math import pi

import numpy as np
from numpy.polynomial import legendre
from scipy.interpolate import BSpline
from scipy.linalg import eigh
from scipy.special import roots_legendre


def modes(star, intervals, gauss=10):
    # The radial displacement U and divergence D are independent cubic splines.
    # Tangential displacement V follows from D=U'+2U/r-6V/r. The affine input
    # (U,V)=(2r,r) is exactly in every space, on a moving free surface.
    nodes, weights = roots_legendre(gauss)
    edges = (1 - np.cos(np.linspace(0, pi, intervals + 1))) / 2
    widths = np.diff(edges)
    r = (edges[:-1, None] + widths[:, None] * (1 + nodes) / 2).ravel()
    dr = (widths[:, None] * weights / 2).ravel()
    knots = np.r_[np.zeros(3), edges, np.ones(3)]
    order = len(knots) - 4
    bs = BSpline(knots, np.eye(order), 3)
    b = bs(r)
    u = np.column_stack((r[:, None] * b, np.zeros_like(b)))
    div = np.column_stack((np.zeros_like(b), r[:, None] ** 2 * b))
    uprime = np.column_stack((b + r[:, None] * bs(r, 1), np.zeros_like(b)))
    v = (r[:, None] * (uprime - div) + 2 * u) / 6
    rho, g, sound2, n2 = star.fields(r)
    mass_weights = dr * rho * r**2

    def inner(a, w):
        return a.T @ (w[:, None] * a)

    mass = inner(u, mass_weights) + 6 * inner(v, mass_weights)
    compressed = div - (g / sound2)[:, None] * u
    stable = np.maximum(0, n2)
    stiff = inner(compressed, mass_weights * sound2) + inner(u, mass_weights * stable)
    rho_edge, g_edge, _, _ = star.fields(1.0)
    surface_u = np.zeros(2 * order)
    surface_u[order - 1] = 1
    stiff += rho_edge * g_edge * np.outer(surface_u, surface_u)

    # Enclosed quadrupole by mass conservation, including a possible surface sheet.
    # Integrate each smooth element to its own Gauss nodes in the Legendre basis.
    coeff = np.linalg.solve(legendre.legvander(nodes, gauss - 1), np.eye(gauss))
    primitive = legendre.legint(coeff, axis=0)
    partial = (
        legendre.legvander(nodes, gauss) - legendre.legvander(np.array([-1.0]), gauss)
    ) @ primitive
    source = ((rho * r**3)[:, None] * (2 * u + 6 * v)).reshape(intervals, gauss, -1)
    segment = (widths / 2)[:, None] * np.einsum("q,eqj->ej", weights, source)
    prefix = np.vstack((np.zeros(2 * order), np.cumsum(segment, axis=0)))
    enclosed = (
        prefix[:-1, None, :] + (widths / 2)[:, None, None] * (partial @ source)
    ).reshape(len(r), -1)
    enclosed -= (rho * r**4)[:, None] * u
    stiff -= (
        4 * pi * (inner(enclosed, dr / r**6) + np.outer(prefix[-1], prefix[-1]) / 5)
    )

    scale = np.sqrt(np.diag(mass))

    def normalized(matrix):
        v = matrix / scale[:, None] / scale[None, :]
        return (v + v.T) / 2

    freq2, eigen = eigh(normalized(stiff), normalized(mass), driver="gvd")
    affine = np.r_[np.full(order, 2.0), np.zeros(order)]
    norm = affine @ mass @ affine
    share = (eigen.T @ ((mass @ affine) / scale)) ** 2 / norm
    neutral = freq2 <= 1e-8
    # A stable complete port cannot assign appreciable amplitude to neutral motion.
    if share[neutral].sum() > 2e-6 or abs(share.sum() - 1) > 2e-9:
        raise ArithmeticError(
            f"Unresolved affine weight {share[neutral].sum()} / {share.sum()}"
        )
    good = ~neutral
    periods = 2 * pi / np.sqrt(freq2[good])
    return dict(
        periods=periods,
        weights=share[good],
        inertia=norm * 4 * pi / 15,
        neutral_weight=share[neutral].sum(),
        minimum_frequency2=freq2.min(),
        convective_mass=float(4 * pi * mass_weights[n2 < 0].sum()),
    )
