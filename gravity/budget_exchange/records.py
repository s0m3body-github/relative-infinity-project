"""Recoil, one-clock echo, process response and published PPN estimates."""

import argparse
import csv
from fractions import Fraction as F
from itertools import pairwise
from math import ceil, floor, prod
from pathlib import Path

from foundations.finite_math.relative_infinity_toolkit_v02 import log_interval

HERE = Path(__file__).resolve().parent


def save(out, name, header, rows):
    with (out / name).open("w", newline="") as f:
        w = csv.writer(f)
        w.writerow(header.split())
        w.writerows(rows)


def shell_segment(radius, left, right):
    """Integral of dr/max(radius,r) as a rational plus the log of a rational."""
    assert 0 <= left <= right and radius > 0
    return (min(radius, right) - min(radius, left)) / radius, max(radius, right) / max(
        radius, left
    )


def shell_path(radius, cuts):
    parts = [shell_segment(radius, i, j) for i, j in pairwise(cuts)]
    return sum(c for c, q in parts), prod(q for c, q in parts)


def echo_leg_solution(L, a, b, k, I, initial_lapse, proper):
    # All times are light lengths. Return the first-order coefficient separately.
    # x_A(0)=0 and x_B(0)=L+baseline_shift. Velocities initially vanish.
    baseline_shift = -k * I if proper else 0
    acceleration_a, acceleration_b = b / L**2, -a / L**2
    mirror_displacement = acceleration_b * L**2 / 2
    receiver_displacement = acceleration_a * (2 * L) ** 2 / 2
    leg1 = baseline_shift + mirror_displacement + (1 + k) * I
    leg2 = baseline_shift + mirror_displacement - receiver_displacement + (1 + k) * I
    return leg1 + leg2 - 2 * L * initial_lapse


def echo_rows():
    L, ra, rb, a, b = map(F, (12, 1, "1.5", 2, 1))
    u = a / ra + b / L
    rows = []
    for cuts in ([F(0), L], [F(0), L / 2, L], [F(0), ra, L / 3, L - rb, L]):
        left = shell_path(ra, cuts)
        right = shell_path(rb, [L - x for x in reversed(cuts)])
        for (offset, ratio), radius in zip((left, right), (ra, rb)):
            assert offset == 1 and ratio == L / radius
        ints = [F(0), F(0)]
        for (offset, ratio), m in zip((left, right), (a, b)):
            bounds = log_interval(ratio, F(1, 10**19))
            for j, key in enumerate(("low", "high")):
                ints[j] += m * (offset + bounds[key])
        for k in (-1, 0, 1):
            for proper in (False, True):
                values = [echo_leg_solution(L, a, b, k, I, u, proper) for I in ints]
                for I, v in zip(ints, values):
                    expected = 2 * (1 if proper else 1 + k) * I - 2 * L * u - a - 2 * b
                    assert v == expected
                assert max(values) - min(values) < F(1, 10**16)
                scale = 10**12
                rows.append(
                    [
                        len(cuts) - 1,
                        k,
                        "proper" if proper else "coordinate",
                        2 * L,
                        F(floor(min(values) * scale), scale),
                        F(ceil(max(values) * scale), scale),
                        2 * b / L,
                        -a / L,
                    ]
                )
    return rows


def stresses():
    a, b, L = F(2), F(1), F(12)
    s = L / 2
    total = a * b / (L * L)
    rows = []
    for r in (s, 2 * s, 8 * s, 64 * s):
        cross = a * b / 4 * (1 / s**2 - 1 / (s**2 + r**2))
        cross_tail = a * b / (4 * (s**2 + r**2))
        self_flux = (a * a + b * b) * r**2 / (8 * (s**2 + r**2) ** 2)
        assert cross + cross_tail == total
        assert abs(total - (cross - self_flux)) <= cross_tail + self_flux
        rows.append(
            [r, cross, self_flux, cross - self_flux, cross_tail + self_flux, total]
        )
    return rows


def process_rows():
    rows = []
    for k in (-1, 0, 1):
        for t in map(F, (0, "1/4", "1/3", "1/2", "3/4")):
            # Rational speed and Lorentz factor on the unit mass shell.
            v = 2 * t / (1 + t * t)
            W = F(1)
            E = W * (1 + t * t) / (1 - t * t)
            p = E * v
            assert E * E == W * W + p * p
            # Implicit derivatives of H² at u=0, evaluated at fixed canonical p.
            H_W = W / E
            H_u = -(W**2 + (1 + k) * p * p) / E
            H_uW = (-2 * W - H_W * H_u) / E
            assert H_W * H_W + v * v == 1
            assert -H_u == E * (1 + k * v * v)
            assert -H_uW == H_W * (1 - k * v * v)
            if k == 1:
                assert -H_uW == H_W**3
            relative = (1 + k) * (E / W) ** 2 - k
            assert relative / (E / W) == -H_u / W
            rows.append([k, v, E / W, H_W, -H_u / W, -H_uW, relative])
    return rows


def run(out):
    out.mkdir(exist_ok=True, parents=True)
    save(
        out,
        "echo.csv",
        "segments k baseline flat_c_tau first_order_low first_order_high emitter_v_at_return reflector_v_at_reflection",
        echo_rows(),
    )
    save(
        out,
        "boundary_flux.csv",
        "disk_radius cross_inward self_outward net_inward remainder_bound whole_force",
        stresses(),
    )
    save(
        out,
        "process.csv",
        "k speed_over_c lorentz clock_factor source_per_rest_energy source_increment_fixed_p pair_weight",
        process_rows(),
    )
    with (HERE / "observations.csv").open() as f:
        estimates = list(csv.DictReader(f))
    rows = []
    for obs in estimates:
        k, error = F(obs["gamma"]), F(obs["quoted_error"])
        for model in (-1, 0, 1):
            rows.append([obs["study"], model, k, error, k - model, (k - model) / error])
    save(
        out,
        "comparisons.csv",
        "study model_k published_k quoted_error data_minus_model residual_in_quoted_errors",
        rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=HERE / "results")
    run(p.parse_args().out)
