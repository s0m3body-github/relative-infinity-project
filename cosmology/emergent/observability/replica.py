"""Periodic wave shots and spatially integrated, momentum-carrying rotor stations."""

import numpy as np


__all__ = ("shot", "station")


# Fifth-order Dormand-Prince formula, omitting the embedded error estimator.
_RK_ROWS = (
    (1 / 5,),
    (3 / 40, 9 / 40),
    (44 / 45, -56 / 15, 32 / 9),
    (19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729),
    (9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656),
    (35 / 384, 0, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84),
)


def _wave_rhs(n):
    """Construct an eighth-order periodic spatial operator and its work arrays."""
    size = 48 * n

    d1 = n * np.array(
        [1 / 280, -4 / 105, 1 / 5, -4 / 5, 0,
         4 / 5, -1 / 5, 4 / 105, -1 / 280],
        dtype=np.float64,
    )
    d2 = (n * n) * np.array(
        [-1 / 560, 8 / 315, -1 / 5, 8 / 5, -205 / 72,
         8 / 5, -1 / 5, 8 / 315, -1 / 560],
        dtype=np.float64,
    )

    transport = np.stack((-d1, -d1, d1, d1))

    # Complex components are stored as interleaved real and imaginary values.
    # A two-element stride in the stencil advances one physical grid point.
    wave_pad = np.empty((4, 2 * size + 16), dtype=np.float64)
    wave_windows = np.lib.stride_tricks.sliding_window_view(
        wave_pad, 17, axis=1
    )[:, :, ::2]

    field_pad = np.empty(size + 8, dtype=np.float64)
    field_windows = np.lib.stride_tricks.sliding_window_view(field_pad, 9)

    b = np.empty(size, dtype=np.complex128)
    density = np.empty((4, size), dtype=np.float64)
    density_tmp = np.empty_like(density)

    def rhs(state, out):
        wave_real = state[:8].reshape(4, 2 * size)
        derivative_real = out[:8].reshape(4, 2 * size)

        wave_pad[:, 8:-8] = wave_real
        wave_pad[:, :8] = wave_real[:, -8:]
        wave_pad[:, -8:] = wave_real[:, :8]
        np.einsum(
            "rjk,rk->rj",
            wave_windows,
            transport,
            out=derivative_real,
            optimize=False,
        )

        waves = wave_real.view(np.complex128)
        u1, u2, v1, v2 = waves
        du1, du2, dv1, dv2 = derivative_real.view(np.complex128)

        f, ft, q, qt, phi, ell = state[8:]

        field_pad[4:-4] = f
        field_pad[:4] = f[-4:]
        field_pad[-4:] = f[:4]
        np.einsum(
            "jk,k->j",
            field_windows,
            d2,
            out=out[9],
            optimize=False,
        )

        np.square(waves.real, out=density)
        np.square(waves.imag, out=density_tmp)
        density[...] += density_tmp

        unorm = density[0] + density[1]
        vnorm = density[2] + density[3]
        d = (density[1] - density[3]) / 3.0

        # B_12 = -sin(phi) - i cos(phi).
        np.sin(phi, out=b.real)
        np.cos(phi, out=b.imag)
        np.negative(b, out=b)
        bc = b.conj()

        bv1 = b * v2
        bv2 = bc * v1
        bu1 = b * u2
        bu2 = bc * u1

        a = u1.conj() * bv1
        c = u2.conj() * bv2
        response = -2.0 * (a.imag + c.imag)
        f2 = f * f
        coupling = 0.5 * f2

        du1 += 1j * (vnorm * u1 - v1) + coupling * bv1
        du2 += 1j * ((vnorm + d) * u2 - v2) + coupling * bv2
        dv1 += 1j * (unorm * v1 - u1) - coupling * bu1
        dv2 += 1j * ((unorm - d) * v2 - u2) - coupling * bu2

        out[8] = ft
        out[9] -= 2.25 * f + q + f * response
        out[10] = qt
        out[11] = -q - f
        out[12] = ell

        # partial_phi R = 2 Re(a - c).
        out[13] = f2 * (c.real - a.real)

    return rhs


def shot(n, sign, phi=None, ell=None):
    """Install fresh waves and return the detector trace and final rotor state."""
    n = int(n)
    if n <= 0 or n % 8:
        raise ValueError("n must be a positive multiple of 8")
    if sign not in (-1, 1):
        raise ValueError("sign must be -1 or +1")

    size = 48 * n
    x = np.arange(-24 * n, 24 * n, dtype=np.float64) / n

    # Eight real rows for four complex waves, then f, ft, q, qt, phi, ell.
    state = np.zeros((14, size), dtype=np.float64)
    waves = state[:8].reshape(4, 2 * size).view(np.complex128)

    s = np.sin(0.85)
    w = s / np.cosh(x * s - 0.425j)
    c1 = 0.5 * (1.0 - 1j * sign)
    c2 = 0.5 * (1.0 + 1j * sign)
    waves[0] = c1 * w
    waves[1] = c2 * w
    waves[2] = c1 * w.conj()
    waves[3] = c2 * w.conj()

    offset = x + 1.5
    support = np.abs(offset) <= 1.0
    state[10, support] = 3.0 * np.cos(
        0.5 * np.pi * offset[support]
    ) ** 8

    if phi is not None:
        state[12] = np.asarray(phi, dtype=np.float64)
    if ell is not None:
        state[13] = np.asarray(ell, dtype=np.float64)

    detector = 25 * n
    trace = np.empty((49, 2), dtype=np.float64)
    trace[0] = state[10:12, detector]

    # Integer step counts put every detector reading exactly on a step.
    steps_per_read = 3 * n // 8
    dt = 1.0 / (3 * n)
    rows = tuple(dt * np.asarray(row, dtype=np.float64) for row in _RK_ROWS)

    rhs = _wave_rhs(n)
    stages = np.empty((6, 14, size), dtype=np.float64)
    work = np.empty_like(state)

    for reading in range(1, 49):
        for _ in range(steps_per_read):
            for j, weights in enumerate(rows):
                rhs(state if j == 0 else work, stages[j])
                np.einsum(
                    "s,sij->ij",
                    weights,
                    stages[:j + 1],
                    out=work,
                    optimize=False,
                )
                work += state
            state, work = work, state

        trace[reading] = state[10:12, detector]

    return trace, state[12].copy(), state[13].copy()


# Even subdivision counts for modified-midpoint extrapolation.
_SUBDIVISIONS = (2, 4, 6, 8, 12, 16, 24, 32)


class _NonpositiveMomentum(Exception):
    pass


def _extrapolate(rhs, initial, left, right, depth=0):
    """Integrate one smooth spatial interval with even-power extrapolation."""
    width = right - left
    if np.all(width == 0.0):
        return initial

    previous = None

    try:
        first = rhs(left, initial)

        for level, count in enumerate(_SUBDIVISIONS):
            h = width / count
            older = initial
            current = initial + h * first

            for j in range(1, count):
                following = older + (2.0 * h) * rhs(left + j * h, current)
                older, current = current, following

            estimate = 0.5 * (
                older + current + h * rhs(right, current)
            )
            row = [estimate]

            for order in range(1, level + 1):
                ratio = count / _SUBDIVISIONS[level - order]
                fine = row[-1]
                coarse = previous[order - 1]
                row.append(fine + (fine - coarse) / (ratio * ratio - 1.0))

            if level >= 3:
                error = np.abs(row[-1] - previous[-1])
                tolerance = 8.0e-15 * (1.0 + np.abs(row[-1]))
                if np.all(error <= tolerance):
                    return row[-1]

            previous = row

    except _NonpositiveMomentum:
        # A midpoint trial can cross zero even when the resolved path does not.
        pass

    if depth >= 20:
        raise ArithmeticError(
            "Station integration failed to resolve a positive-momentum transit"
        )

    middle = 0.5 * (left + right)
    halfway = _extrapolate(rhs, initial, left, middle, depth + 1)
    return _extrapolate(rhs, halfway, middle, right, depth + 1)


def _gate_path(theta, omega, momentum, E, height, start=0.0, stop=4.0):
    """Integrate a gate in r = 32(y - gate_start), retaining physical impulse."""
    # The four accumulated quantities are elapsed time, rotor impulse,
    # its time integral, and physical slider momentum change.
    accumulated = np.zeros((4, momentum.size), dtype=np.float64)

    for low, high, slope in ((0.0, 1.0, 1), (1.0, 3.0, 0), (3.0, 4.0, -1)):
        left = np.clip(start, low, high)
        right = np.clip(stop, low, high)

        if np.all(right <= left):
            continue

        def rhs(r, values):
            elapsed, impulse, angle_correction, delta_p = values
            p = momentum + delta_p

            if np.any(p <= 0.0):
                raise _NonpositiveMomentum

            inverse_speed = E / p
            time_rate = inverse_speed / 32.0
            angle = theta + omega * elapsed + 2.0 * angle_correction

            if slope:
                z = r if slope > 0 else 4.0 - r
                z2 = z * z
                k = height * z2 * z * (10.0 + z * (-15.0 + 6.0 * z))
                dk_dr = (
                    slope * height * 30.0 * z2 * (1.0 - z) ** 2
                )
            else:
                k = height
                dk_dr = 0.0

            result = np.empty_like(values)
            result[0] = time_rate
            result[1] = -k * np.sin(angle) * time_rate
            result[2] = impulse * time_rate

            if slope:
                one_minus_cos = 2.0 * np.sin(0.5 * angle) ** 2
                result[3] = -dk_dr * one_minus_cos * inverse_speed
            else:
                result[3].fill(0.0)

            return result

        accumulated = _extrapolate(rhs, accumulated, left, right)

    if np.any(momentum + accumulated[3] <= 0.0):
        raise ArithmeticError("Nonpositive physical momentum at gate exit")

    return accumulated


def _coast(state, duration, E):
    phi, ell, psi, m, y, p = state
    return (
        phi + duration * ell,
        ell,
        psi + duration * m,
        m,
        y + duration * (p / E),
        p,
    )


def _gate_update(state, path, position):
    phi, ell, psi, m, _, p = state
    elapsed, impulse, angle_correction, delta_p = path

    return (
        phi + ell * elapsed + angle_correction,
        ell + impulse,
        psi + m * elapsed - angle_correction,
        m - impulse,
        position,
        p + delta_p,
    )


def _select(state, mask):
    return tuple(component[mask] for component in state)


def _partial_gate(state, E, height, gate, start, duration, full_time):
    """Locate a fixed-time reading inside a gate by monotone transit inversion."""
    phi, ell, psi, m, _, p = state
    theta = phi - psi
    omega = ell - m

    lower = start.copy()
    upper = np.full_like(lower, 4.0)
    r = lower + (upper - lower) * (duration / full_time)

    for _ in range(56):
        path = _gate_path(theta, omega, p, E, height, start, r)
        error = path[0] - duration
        converged = np.abs(error) <= 2.0e-14 * (1.0 + duration)

        if np.all(converged):
            return _gate_update(state, path, gate + r / 32.0)

        lower = np.where(error < 0.0, r, lower)
        upper = np.where(error > 0.0, r, upper)

        newton = r - error * (32.0 * (p + path[3]) / E)
        inside = (newton > lower) & (newton < upper)
        trial = np.where(inside, newton, 0.5 * (lower + upper))
        r = np.where(converged, r, trial)

    raise ArithmeticError("Unable to locate the fixed-time station reading")


def station(n, i, E, state):
    """Advance the carried station state to the scheduled wave start."""
    n = int(n)
    i = int(i)
    E = float(E)

    if n <= 0 or n % 8:
        raise ValueError("n must be a positive multiple of 8")
    if i < 0:
        raise ValueError("i must be nonnegative")
    if not np.isfinite(E) or E <= 0.0:
        raise ValueError("E must be a positive finite mass")
    if len(state) != 6:
        raise ValueError("state must contain phi, ell, psi, m, y, P")

    size = 48 * n
    current = tuple(np.asarray(a, dtype=np.float64) for a in state)

    if any(a.shape != (size,) for a in current):
        raise ValueError("Each station array must have shape (48*n,)")
    if np.any(current[5] <= 0.0):
        raise ValueError("Physical slider momentum must remain positive")

    base = 78.25 * i

    # Times are measured relative to this cycle's first spatial gate.
    clock = np.full(size, 0.0 if i == 0 else -5.875, dtype=np.float64)
    read_time = 66.375
    saved_readings = []

    for offset, height in (
        (0.0, 0.5 * (4.0 / 3.0) * (4.0 / 21.0)),
        (42.125, 0.5 * (4.0 / 3.0) * (11.0 / 21.0)),
    ):
        gate = base + offset
        y = current[4]
        p = current[5]
        approach = np.maximum(gate - y, 0.0) * (E / p)
        arrival = clock + approach

        # Preserve a scheduled reading that precedes a delayed gate arrival.
        before = (clock <= read_time) & (arrival > read_time)
        if np.any(before):
            saved_readings.append(
                (
                    before,
                    _coast(
                        _select(current, before),
                        read_time - clock[before],
                        E,
                    ),
                )
            )

        coasted = _coast(current, approach, E)
        entrance_y = np.maximum(y, gate)
        entrance = (
            coasted[0],
            coasted[1],
            coasted[2],
            coasted[3],
            entrance_y,
            coasted[5],
        )

        phi, ell, psi, m, _, p = entrance
        start = np.clip(32.0 * (entrance_y - gate), 0.0, 4.0)
        spatial_start = 0.0 if np.all(start == 0.0) else start

        path = _gate_path(
            phi - psi,
            ell - m,
            p,
            E,
            height,
            spatial_start,
            4.0,
        )
        exit_time = arrival + path[0]

        inside = (arrival <= read_time) & (exit_time > read_time)
        if np.any(inside):
            saved_readings.append(
                (
                    inside,
                    _partial_gate(
                        _select(entrance, inside),
                        E,
                        height,
                        gate,
                        start[inside],
                        read_time - arrival[inside],
                        path[0, inside],
                    ),
                )
            )

        exit_y = np.maximum(entrance_y, gate + 0.125)
        current = _gate_update(entrance, path, exit_y)
        clock = exit_time

    minimum_slack = float(42.375 - np.max(clock))

    remaining = np.maximum(read_time - clock, 0.0)
    result = tuple(a.copy() for a in _coast(current, remaining, E))

    for mask, reading in saved_readings:
        for destination, values in zip(result, reading):
            destination[mask] = values

    return result, minimum_slack
