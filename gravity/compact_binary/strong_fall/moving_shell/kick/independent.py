"""Independent floating-point replay of the exact causal equations and stress fluxes."""

import argparse
import json
from fractions import Fraction
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, quad, simpson, solve_ivp
from scipy.interpolate import RegularGridInterpolator
from scipy.optimize import brentq


def replay(storage, later, bins, at_return=False):
    x = (1 - sqrt(1 - 8 * 0.079)) / 2
    mu = x - x * x / 2
    width = 1 / 16
    reflection = width if later else 2 * width
    end = reflection + int(at_return)
    grid = np.linspace(0, end, bins + 1)
    qgrid = np.linspace(0, 2 * end, 2 * bins + 1)
    step = end / bins

    def speed(r):
        return np.exp(2 * x * (1 - 1 / r))

    geometry = solve_ivp(
        lambda _, r: speed(r),
        (0, end),
        [1.0],
        dense_output=True,
        rtol=3e-13,
        atol=2e-15,
    ).sol
    r = geometry(qgrid / 2)[0]
    profile = speed(r) ** 2 * (2 * x / r**3 - x * x / r**4)
    potential = profile[
        np.maximum(0, np.arange(len(qgrid))[None, :] - np.arange(len(grid))[:, None])
    ]
    tail = np.zeros_like(grid)

    def drive(t):
        s = t / width
        return 30 * s * s * (1 - s) ** 2 if 0 < s < 1 else 0.0

    def rates(t, values):
        a, y, v = values[:3]
        b = a + x * y
        outgoing = x * b - np.interp(t, grid, tail)
        forcing = x * (drive(t) - 2 * (a + y))
        adot = values[3] if storage else (forcing + outgoing - x * v) / 2
        gradient = outgoing - adot - x * v
        result = [adot, v, x * (gradient - 2 * a - y + drive(t)) / mu]
        if storage:
            result.append((forcing - adot + gradient) / storage)
        return result

    h = np.zeros_like(potential)
    diag = np.arange(len(grid))
    for _ in range(12):
        prev = h
        source = potential * prev
        inner = cumulative_trapezoid(source, dx=step, axis=0, initial=0)
        tail = 0.5 * inner[diag, diag]
        state = solve_ivp(
            rates,
            (0, end),
            np.zeros(4 if storage else 3),
            rtol=2e-11,
            atol=1e-14,
            max_step=width / 24,
            dense_output=True,
        ).sol
        states = state(grid)
        b = states[0] + x * states[1]
        area = cumulative_trapezoid(inner, dx=step, axis=1, initial=0)
        h = b[:, None] - (area - area[diag, diag, None]) / 4
        h[qgrid[None, :] < grid[:, None]] = 0
        if np.max(np.abs(h - prev)) < 5e-14:
            break
    else:
        raise ArithmeticError("Characteristic iteration failed to converge")
    # Differentiate the two characteristic integrals before interpolating. This
    # gives local momentum density and stress without using their shell balance.
    source = potential * h
    inner = cumulative_trapezoid(source, dx=step, axis=0, initial=0)
    along = cumulative_trapezoid(source, dx=step, axis=1, initial=0)
    bdot = np.array(
        [rates(t, z)[0] + x * z[2] for t, z in zip(grid, states.T, strict=True)]
    )
    hp = (
        bdot[:, None]
        + (inner[diag, diag, None] - (along - along[diag, diag, None])) / 4
    )
    hq = -inner / 4
    field = RegularGridInterpolator(
        (grid, qgrid), np.stack([h, hp, hq], axis=-1), bounds_error=True
    )

    def at(t, xi):
        t, xi = np.broadcast_arrays(t, xi)
        p = t - xi
        values = field(np.column_stack([np.maximum(0, p.ravel()), (t + xi).ravel()]))
        values[p.ravel() < 0] = 0
        return values.T

    def a(t):
        return state(t)[0] if t > 0 else 0.0

    a_reflect, y_reflect = state(reflection)[:2]
    v = state(end)[2]
    # Integrate each null leg and the central clock separately.
    outward = quad(
        lambda r: a(reflection - 2 + 2 * r) / r, 1 - reflection / 2, 1, epsabs=5e-13
    )[0]
    inward = quad(
        lambda r: (a_reflect - a(reflection - 2 * r)) / r,
        0,
        1,
        points=[reflection / 2],
        epsabs=5e-13,
    )[0]
    clock = -quad(
        lambda t: rates(t, state(t))[0], 0, reflection, points=[width], epsabs=5e-13
    )[0]
    echo = (y_reflect + outward + inward + clock) * sqrt(1 - x)
    A, Y = simpson(states[:2], x=grid, axis=1)
    material = x * (width - A - Y)

    def cut(radius):
        xi_cut = brentq(lambda z: geometry(z)[0] - radius, 0, end)
        xi = np.linspace(0, xi_cut, bins + 1)
        rr = geometry(xi)[0]
        _, hp, hq = at(end, xi)
        field_momentum = x * simpson((hp + hq) / (rr * np.sqrt(speed(rr))), x=xi)
        times = np.linspace(xi_cut, end, bins + 1)
        hh, hp, hq = at(times, xi_cut)
        vel = speed(radius)
        z = np.sqrt(vel) * hh / radius
        radial = (x / radius**2 - 1 / radius) * z + (hq - hp) / (radius * np.sqrt(vel))
        impulse = -x * simpson(radial, x=times)
        Wcut = simpson(z, x=times)
        eq_integrand = []
        for coordinate, R in zip(xi, rr, strict=True):
            sample = np.linspace(coordinate, end, bins + 1)
            hh = at(sample, coordinate)[0]
            eq_integrand.append(simpson(hh, x=sample) * speed(R) ** 1.5 / R**3)
        equator = x * x * Y + 2 * x * (
            Wcut / radius - (A + x * Y) + simpson(eq_integrand, x=xi)
        )
        return {
            "body": mu * v,
            "field": field_momentum,
            "outward_impulse": impulse,
            "material_traction": material,
            "field_traction": equator,
            "balance_residual": mu * v + field_momentum + impulse - material - equator,
        }

    return {
        "echo": echo,
        "mirror": y_reflect,
        "outward": outward,
        "inward": inward,
        "central_clock": clock,
        "cut_33_over_32": cut(33 / 32),
        "cut_65_over_64": cut(65 / 64),
    }


def study(bins, at_return=False):
    return {
        f"{storage}-{pulse}": replay(storage, pulse == "late", bins, at_return)
        for storage in (0, 1)
        for pulse in ("early", "late")
    }


def compare_grids(bins):
    from . import response

    result = {}
    cut_names = (("cut_33_over_32", "33/32"), ("cut_65_over_64", "65/64"))
    physical = {
        "body": "body_momentum",
        "field": "field_momentum_interval",
        "outward_impulse": "cut_impulse",
        "material_traction": "equator_material_impulse",
        "field_traction": "equator_field_impulse",
    }
    for event, n, at_return in (
        ("reflection", bins, False),
        ("return", 2 * bins, True),
    ):
        coarse, fine = study(n, at_return), study(2 * n, at_return)
        change = balance = 0.0
        echo_change = 0.0
        for key, row in fine.items():
            storage, pulse = key.split("-")
            echo_change = max(echo_change, abs(row["echo"] - coarse[key]["echo"]))
            for name, r in cut_names:
                certified = response.solve(int(storage), pulse == "late", cut=r)
                if not certified["echo"].contains(Fraction(str(row["echo"]))):
                    raise ArithmeticError(
                        "Integrated null legs fall outside the clock enclosure"
                    )
                flux = row[name]
                for measured, interval in physical.items():
                    change = max(
                        change, abs(flux[measured] - coarse[key][name][measured])
                    )
                    if not at_return and not certified[interval].contains(
                        Fraction(str(flux[measured]))
                    ):
                        raise ArithmeticError(
                            f"{key} {name} {measured} outside finite enclosure"
                        )
                balance = max(balance, abs(flux["balance_residual"]))
        result[event] = {
            "grids": [n, 2 * n],
            "max_echo_change": echo_change,
            "max_momentum_change": change,
            "max_absolute_balance_residual": balance,
            "fine": fine,
        }
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bins", type=int, default=256)
    parser.add_argument(
        "--at-return",
        action="store_true",
        help="Track both momentum cuts through the central return event",
    )
    parser.add_argument(
        "--verify",
        action="store_true",
        help="Verify both events, both cuts and the interval clock at two resolutions",
    )
    parser.add_argument("--out", required=True, type=Path)
    args = parser.parse_args()
    args.out.parent.mkdir(parents=True, exist_ok=True)
    results = (
        compare_grids(args.bins) if args.verify else study(args.bins, args.at_return)
    )
    args.out.write_text(json.dumps(results, indent=2, allow_nan=False) + "\n")
