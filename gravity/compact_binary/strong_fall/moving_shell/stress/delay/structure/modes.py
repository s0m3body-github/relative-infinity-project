"""Independent quadrupole check using a self-gravitating barotropic fluid, in G=M=R=1."""

import argparse
import json
from math import pi
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import eigh
from scipy.special import roots_legendre

from .stellar import polytrope


def background():
    index = 1.5
    start = 1e-6

    def flow(x, state):
        theta, mass = state
        return [-mass / x**2, x**2 * max(0, theta) ** index]

    def surface(x, state):
        return state[0]

    surface.terminal = True
    result = solve_ivp(
        flow,
        (start, 5),
        (1 - start**2 / 6, start**3 / 3),
        events=surface,
        dense_output=True,
        method="DOP853",
        rtol=2e-13,
        atol=1e-15,
        max_step=0.025,
    )
    if not result.success or len(result.t_events[0]) != 1:
        raise ArithmeticError("Could not locate the free surface")
    edge = result.t_events[0][0]
    mass = result.y_events[0][0][1]
    central = edge**3 / (4 * pi * mass)

    def density(r):
        x = edge * r
        theta, enclosed = result.sol(np.maximum(x, start).ravel())
        theta = np.maximum(
            0, np.where(x < start, 1 - x * x / 6, theta.reshape(x.shape))
        )
        enclosed = np.where(x < start, x**3 / 3, enclosed.reshape(x.shape))
        rho = central * theta**index
        derivative = -central * index * theta ** (index - 1) * enclosed / (edge * r**2)
        sound2 = theta * edge / (index * mass)
        return rho, derivative, sound2

    return density


def quadrupoles(points, order=5):
    density = background()
    u, weight = roots_legendre(points)
    angle = pi * (u + 1) / 2
    r = (1 - np.cos(angle)) / 2
    dr = pi / 4 * weight * np.sin(angle)
    rho, derivative, sound2 = density(r)
    # Inner and outer multipole integrals evaluated on separate smooth intervals.
    inner = r[:, None] * r[None, :]
    outer = r[:, None] + (1 - r[:, None]) * r[None, :]
    rho_in, _, _ = density(inner)
    rho_out, _, _ = density(outer)
    ell = 2
    angular = ell * (ell + 1)
    f, gradients, perturbations, potentials = [], [], [], []
    for j in range(order):
        p = ell + 2 * j
        f.append(r**p)
        gradients.append(p * r ** (p - 1))
        perturbations.append(
            -p * derivative * r ** (p - 1)
            - (p * (p + 1) - angular) * rho * r ** (p - 2)
        )
        inside = (
            ell
            * (p + ell + 1)
            * ((rho_in * inner ** (p + ell)) @ dr)
            * r
            / r ** (ell + 1)
        )
        outside = np.zeros_like(r)
        if p > ell:
            outside = (
                (ell + 1)
                * (ell - p)
                * ((rho_out * outer ** (p - ell - 1)) @ dr)
                * (1 - r)
                * r**ell
            )
        potentials.append(-4 * pi / (2 * ell + 1) * (inside + outside))
    f, gradients, delta, phi = map(np.array, (f, gradients, perturbations, potentials))
    inertia = (gradients * (dr * rho * r**2)) @ gradients.T + angular * (
        f * (dr * rho)
    ) @ f.T
    stiffness = (delta * (dr * r**2)) @ (delta * (sound2 / rho) + phi).T
    asymmetry = np.max(np.abs(stiffness - stiffness.T))
    stiffness = (stiffness + stiffness.T) / 2
    inertia_factor = 8 * pi / 3 * np.dot(dr, rho * r**4)
    result = []
    for size in range(1, order + 1):
        k = stiffness[:size, :size]
        m = inertia[:size, :size]
        values, vectors = eigh(k, m)
        weights = (m[0] @ vectors) ** 2 / m[0, 0]
        result.append(
            dict(
                trial_functions=size,
                f_frequency2=float(values[0]),
                f_weight=float(weights[0]),
                weight_sum=float(sum(weights)),
                static_apsidal=float(1.5 * inertia_factor * np.sum(weights / values)),
            )
        )
    return dict(
        points=points,
        inertia=inertia_factor,
        stiffness_asymmetry=asymmetry,
        variational_solutions=result,
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    repeats = [quadrupoles(n) for n in (48, 96)]
    affine = polytrope(1.5)
    for grid in repeats:
        sequence = grid["variational_solutions"]
        first, last = sequence[0], sequence[-1]
        assert abs(first["f_frequency2"] - affine.frequency2) < 1e-7
        assert abs(last["static_apsidal"] - affine.apsidal) < 1e-7
        assert abs(last["f_frequency2"] - 2.119) < 0.0005
        assert all(abs(row["weight_sum"] - 1) < 1e-10 for row in sequence)
        assert all(
            a["f_frequency2"] >= b["f_frequency2"] - 1e-12
            for a, b in zip(sequence, sequence[1:])
        )
    (out / "modes.json").write_text(
        json.dumps(repeats, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
