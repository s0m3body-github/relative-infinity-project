"""Two smooth mass profiles, their recoil and an echo timed by the first body."""

from itertools import product
from math import sin, pi, sqrt, prod
import numpy as np
from .transfer import rest_frame, susceptibility
from .split import solve

MODES = tuple(n for n in product((-1, 0, 1), repeat=3) if any(n))
MASS_A, MASS_B = 2, 1
SEPARATION = 0.25


def source_mode(n):
    shape = 2.0 ** (-sum(bool(i) for i in n))
    return shape * (MASS_A + MASS_B * (1j) ** (-n[0])), shape


def poly_at(poly, x):
    return np.polynomial.polynomial.polyval(x, [float(v) for v in poly.coeffs()])


def record(tilt, cells, phi):
    _, B = rest_frame(tilt)
    length_scale = sqrt(float(B[0, 0]))
    length = SEPARATION * length_scale
    inverse = np.linalg.inv(np.array(B.table(), float))
    phi_a = path = a_a = a_b = cm_a = cm_b = 0.0
    for n, value in phi.items():
        modes = np.array(n)
        _, shape = source_mode(n)
        if max(map(abs, n)) > 1:
            shape = 0.0
        refl = 1j ** n[0]
        if cells:
            angle = 2 * pi * modes / cells
            interp = (2 + np.cos(angle)) / 3
            spatial = prod(interp)
            deriv = 1j * np.sin(angle[0]) * cells * prod(interp[1:])
            deposit = prod(np.sinc(modes / cells) ** 4)
            # Integrate the four cubic cardinal weights in each crossed cell.
            z = np.exp(1j * angle[0])
            cell = (1 / z + 11 + 11 * z + z * z) / 24
            line = (
                cell
                * sum(z**j for j in range(cells // 4))
                * 4
                / cells
                * prod(interp[1:])
            )
        else:
            spatial = deposit = 1.0
            deriv = 2j * pi * n[0]
            line = (refl - 1) / (2j * pi * n[0] * SEPARATION) if n[0] else 1.0
        phi_a += (value * spatial).real
        path += (value * line).real
        a_a -= (value * deriv).real / length_scale
        a_b -= (value * deriv * refl).real / length_scale
        gradient = 2j * pi * modes * value * shape * deposit
        # First contravariant coordinate of each mass-weighted centre acceleration.
        cm_a -= (inverse[0] @ gradient).real
        cm_b -= (inverse[0] @ (gradient * refl)).real
    echo = 2 * length * (phi_a - path) + length**2 * (a_b - 2 * a_a)
    return dict(
        empty_echo=2 * length,
        clock_change_per_G=echo,
        recoil_a=cm_a,
        recoil_b=cm_b,
        marker_a=a_a,
        marker_b=a_b,
        momentum_residual=MASS_A * cm_a + MASS_B * cm_b,
    )


def study(tilt, cells, *, split=True):
    if cells and (cells < 8 or cells % 4):
        raise ValueError("Both markers must be cell centres on the periodic box")
    k2, B = rest_frame(tilt)
    kappa = sqrt(float(k2))
    nphi, loads = {}, {}
    for n in MODES:
        num, den = susceptibility(tilt, n)
        rho, _ = source_mode(n)
        if cells:
            x = 4 * sin(pi / cells) ** 2
            deposit = prod(np.sinc(np.array(n) / cells) ** 4)
            rhs = -4 * pi * rho * deposit / (kappa * cells**2)
            loads[n] = rhs
            nphi[n] = -rhs / (2 * float(k2)) * poly_at(num, x) / (x * poly_at(den, x))
        else:
            nphi[n] = rho * float(num[0] / den[0]) / (2 * pi * kappa**3)
    result = record(tilt, cells, nphi)
    if split and cells:
        q, residual = solve(tilt, cells, loads)
        recovered = {n: -v / (2 * float(k2)) for n, v in q.items()}
        other = record(tilt, cells, recovered)
        result.update(
            split_difference=other["clock_change_per_G"] - result["clock_change_per_G"],
            split_recoil_difference=other["recoil_a"] - result["recoil_a"],
            split_field_difference=max(
                abs(v - nphi.get(n, 0)) for n, v in recovered.items()
            ),
            split_residual=residual,
        )
    if split and cells:
        from .retarded import propagate

        last, checks = propagate(tilt, cells, loads, kappa, result["empty_echo"])
        replay = record(tilt, cells, last)
        result.update(
            checks,
            retarded_echo_difference=replay["clock_change_per_G"]
            - result["clock_change_per_G"],
        )
    return dict(tilt=tilt, cells=cells, **result)


if __name__ == "__main__":
    import json

    print(
        json.dumps(
            [study(t, n) for t in (1, -1) for n in (16, 32, 64, 128, 0)], indent=2
        )
    )
