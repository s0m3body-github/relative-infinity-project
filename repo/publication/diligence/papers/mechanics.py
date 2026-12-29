"""Rebuild all phases and nominal alphabets without the witness list or elliptic functions."""

from fractions import Fraction
from math import cosh, gcd, pi, sin, sqrt
import numpy as np
from numba import njit

CAPS = (128, 216, 256, 512, 1024)
TIMES = tuple(range(0, 13, 2))


def catalogue(cap):
    return sorted(
        Fraction(p, q)
        for q in range(1, cap + 1)
        for p in range(1, 101 * q // 1800 + 1)
        if 200 * p >= 11 * q and gcd(p, q) == 1
    )


def counts(cap):
    slopes = catalogue(cap)
    return dict(starts=len(slopes), states=sum(x.denominator for x in slopes))


def inside(theta, q, beta):
    # Numerator in units of 1/100000 degree with denominator q.
    return abs((theta + 17600000 * q) % (36000000 * q) - 18000000 * q) < beta * q


def suffixes(cap, beta):
    words = set()
    width = 2 * cap
    mask = (1 << width) - 1
    closest = None
    for s in catalogue(cap):
        p, q = s.numerator, s.denominator
        word = 0
        for n in range(q):
            angle = 36000000 * ((n * p) % q)
            gap = abs(
                abs((angle + 17600000 * q) % (36000000 * q) - 18000000 * q) - beta * q
            )
            margin = Fraction(gap, 100000 * q)
            closest = margin if closest is None else min(closest, margin)
            word |= int(inside(angle, q, beta)) << n
        stream = 0
        for _ in range(2 + width // q):
            stream = (stream << q) | word
        words.update((stream >> i) & mask for i in range(q))
    return dict(
        **counts(cap), distinct=len(words), minimum_boundary_distance_deg=str(closest)
    )


def parameters(cap):
    values = [18 * s for s in catalogue(cap)]
    g = [(a + b) / 2 for a, b in zip(values, values[1:])]
    gap, idx = min((b - a, i) for i, (a, b) in enumerate(zip(values, values[1:])))
    return np.array(values, float), np.array(g, float), float(gap / 4), idx


@njit
def path(h, s, steps, end):
    # RK4 on the signed separation and relative velocity, in physical time.
    # After an exit, energy and direction give the final free velocity exactly.
    v = 2 * sqrt(2 / 3) * sin(pi * h / 6)
    force = pi * (2 / 3) * sin(pi * s / 6) ** 2
    r, z = 1.0, -v
    dt = 1.0 / steps
    out = np.zeros(end // 2 + 1)
    exit_step = 0
    for n in range(1, end * steps + 1):
        a = force * sin(pi * r)
        b = force * sin(pi * (r + 0.5 * dt * z))
        c = force * sin(pi * (r + 0.5 * dt * (z + 0.5 * dt * a)))
        d = force * sin(pi * (r + dt * (z + 0.5 * dt * b)))
        r += dt * (z + dt * (a + b + c) / 6)
        z += dt * (a + 2 * b + 2 * c + d) / 6
        if abs(r) >= 1:
            exit_step = n
            for j in range((n + 2 * steps - 1) // (2 * steps), len(out)):
                out[j] = v if r > 0 else 0.0
            break
        if n % (2 * steps) == 0:
            out[n // (2 * steps)] = (v + z) / 2
    return out, exit_step


@njit
def traces(h, x, steps):
    data = np.empty((7, len(x), len(h)))
    for i in range(len(x)):
        for j in range(len(h)):
            data[:, i, j] = path(h[j], x[i], steps, 12)[0]
    return data


def contact_control():
    v = 2 * sqrt(2 / 3) * sin(pi / 6)
    # Check before large sensitivity to the floating-point energy mismatch.
    critical, stop = path(1.0, 1.0, 512, 8)
    expected = [v * (1 - 1 / cosh(pi * v * j)) / 2 for j in range(5)]
    a, t = path(1.0, 0.99, 256, 12)
    b, u = path(1.0, 1.01, 256, 12)
    return dict(
        critical_error=float(max(abs(critical - expected))),
        critical_exit=stop,
        passed=bool(t and a[-1] == 0),
        reflected=bool(u and abs(b[-1] - v) < 1e-12),
    )


def bank(cap, steps):
    x, h, e, j = parameters(cap)
    data = [traces(h, x + i * e, steps) for i in (-1, 0, 1)]
    counts = []
    closest = 1.0
    worst = 0.0
    for low, high in ((data[1], data[1]), (data[0], data[2])):
        row = []
        for a, b in zip(low, high):
            # For each left endpoint locate the furthest common right endpoint.
            # The paper proves monotonicity on all intermediate samples.
            worst = max(
                worst,
                float(np.max(-np.diff(a, axis=0))),
                float(np.max(-np.diff(b, axis=0))),
            )
            width = 1
            right = 0
            for left in range(len(x)):
                right = max(left, right)
                while right + 1 < len(x):
                    margin = float(np.max(a[right + 1] - b[left])) - 0.2
                    closest = min(closest, abs(margin))
                    if margin > 0:
                        break
                    right += 1
                width = max(width, right - left + 1)
            row.append(width)
        counts.append(row)
    v0, t0 = path(h[j], x[j] + e, steps, 12)
    v1, t1 = path(h[j], x[j + 1] - e, steps, 12)
    return dict(
        counts=counts,
        minimum_margin=closest,
        order_defect=worst,
        closest_station=j + 1,
        at_ten=float(v1[5] - v0[5]),
        unfinished_at_ten=bool(
            (t0 == 0 or t0 > steps * 10) and (t1 == 0 or t1 > steps * 10)
        ),
    )


def fixed(steps):
    x, h, e, j = parameters(1024)
    h[j - 1] -= 5e-6
    h[j] += 5e-6
    samples = [x[j - 1] + e, x[j], x[j + 1] - e]
    times = [path(g, s, steps, 14)[1] for g in h for s in samples]
    early = [
        min(
            path(g, x[k + 1] - e, steps, 12)[0][m] - path(g, x[k] + e, steps, 12)[0][m]
            for k, g in enumerate(h)
        )
        for m in (5, 6)
    ]
    widths = []
    for m in (5, 6):
        a = path(h[j] - 9.5e-6, x[j] + e, steps, 12)[0][m]
        b = path(h[j] - 0.5e-6, x[j + 1] - e, steps, 12)[0][m]
        # All other stations are nominal for this two-bank control.
        others = parameters(1024)[1]
        widths.append(
            float(
                max(
                    [abs(b - a)]
                    + [
                        abs(
                            path(g, x[j + 1] - e, steps, 12)[0][m]
                            - path(g, x[j] + e, steps, 12)[0][m]
                        )
                        for k, g in enumerate(others)
                        if k != j
                    ]
                )
            )
        )
    late = [path(g, s, steps, 14)[0][-1] for g in h for s in samples]
    return dict(
        all_exited=bool(min(times) > 0),
        latest_step_time=max(times) / steps,
        identical=all(len(set(late[k : k + 3])) == 1 for k in range(0, len(late), 3)),
        single_bank=list(map(float, early)),
        two_banks=widths,
    )
