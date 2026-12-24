"""Periodic staggered Maxwell and clock updates in a real Fourier basis."""

from math import sqrt
import numpy as np
from numba import njit
from scipy.fft import dct

from . import solve

SHELL = 0.875
STENCIL = {"nearest": 0.0, "balanced": 1 / 32, "fourth": 1 / 24}
MODES = ("supported", "unsupported", "driven", "flexible")


def peak(x):
    return float(np.max(np.abs(x)))


def profile(n, a, p):
    """Cosines of x faces and y,z nodes. Each density has unit total mass."""
    half = n // 2
    i, j, k = np.ogrid[:half, : half + 1, : half + 1]
    f = np.maximum(0.0, 1 - ((i + 0.5) ** 2 + j * j + k * k) * (8 / (n * a)) ** 2) ** p
    for axis in (2, 1, 0):
        f = dct(f, type=2 if axis == 0 else 1, axis=axis, overwrite_x=True, workers=1)
    f /= float(f[0, 0, 0])
    # The x Nyquist mode of the even face profile vanishes exactly.
    return np.pad(f, ((0, 1), (0, 0), (0, 0)))


def moments(h, a, p, unsupported, d):
    """Independent real-space discrete monopole and moment of the unit transport."""
    r = int(np.ceil(1 / h)) + 3
    x = np.arange(-r, r + 1)
    r2 = h**2 * (
        (x[:, None, None] + 0.5) ** 2 + x[None, :, None] ** 2 + x[None, None, :] ** 2
    )

    def density(size):
        f = np.maximum(1.0 - r2 / size**2, 0.0) ** p
        return f / f.sum()

    s = density(a)
    if not unsupported:
        s -= density(1.0)
    # Negative divergence of face transport.
    j = (
        (1 + 3 * d) * (np.roll(s, 1, axis=0) - s)
        + d * (np.roll(s, -1, axis=0) - np.roll(s, 2, axis=0))
    ) / h
    return float(j.sum()), float(np.sum(j * x[:, None, None]) * h)


@njit
def advance(
    state, pol, src, aux, kx, perp, w, probes, dt, v2, q, u, velocity, du, far, readings
):
    """One exact lattice step. Fold all sign partners with the quadrature weights."""
    ex, ey, b, phi, mom = state
    axis, diag, face, sine, slant = probes
    force = back = axial = transverse = oblique = clock = side = 0.0
    m = len(w)
    for i in range(m):
        dx = kx[i]
        for j in range(m):
            fx = fs = rx = rs = 0.0
            for k in range(m):
                dy = perp[j, k]
                p = pol[i, j, k]
                source = src[i, j, k]
                support = aux[i, j, k]
                x = ex[i, j, k]
                y = ey[i, j, k]
                s = phi[i, j, k]
                z = b[i, j, k] + dt * (dx * y - dy * x)
                pi = mom[i, j, k] + dt * (
                    source * q + support * u - (dx * dx + dy * dy) * s
                )
                x += dt * (dy * z - p * velocity)
                s += dt * v2 * pi
                ex[i, j, k] = x
                ey[i, j, k] = y - dt * dx * z
                phi[i, j, k] = s
                b[i, j, k] = z
                mom[i, j, k] = pi
                rx += w[k] * x
                rs += w[k] * s
                fx += w[k] * (p * x + source * s)
                fs += w[k] * support * s
            weight = w[i] * w[j] / 512.0
            force += weight * fx
            back += weight * fs
            e = rx * face[i] * weight
            axial += e * axis[i]
            transverse += e * axis[j]
            oblique += e * diag[i] * diag[j]
            clock -= rs * weight * sine[i]
            side -= rs * weight * slant[i] * diag[j]
            for idx in range(len(far)):
                readings[2 * idx] += e * far[idx, 0, i] * far[idx, 0, j]
                readings[2 * idx + 1] -= rs * weight * far[idx, 1, i] * far[idx, 0, j]
    return force, back, axial, transverse, oblique, clock, side


@njit
def balance(state, pol, src, aux, kx, perp, w, dt, v2, q, u, velocity, du):
    """Reconstruct the last drift for the invariant. Bound divergence at every node."""
    ex, ey, b, phi, mom = state
    energy = gauss = 0.0
    m = len(w)
    for i in range(m):
        dx = kx[i]
        for j in range(m):
            total = bound = 0.0
            for k in range(m):
                dy = perp[j, k]
                p = pol[i, j, k]
                x, y = ex[i, j, k], ey[i, j, k]
                z = b[i, j, k]
                s, pi = phi[i, j, k], mom[i, j, k]
                s0 = s - dt * v2 * pi
                x0 = x - dt * (dy * z - p * velocity)
                y0 = y + dt * dx * z
                coupling = src[i, j, k] * (s0 * q + s * (q - dt * velocity)) + aux[
                    i, j, k
                ] * (s0 * u + s * (u - dt * du))
                total += w[k] * (
                    x * x0
                    + y * y0
                    + z * z
                    + v2 * pi * pi
                    + (dx * dx + dy * dy) * s * s0
                    - coupling
                )
                bound += w[k] * abs(dx * (x + p * q) + dy * y)
            energy += w[i] * w[j] * total / 512.0
            gauss += w[i] * w[j] * bound / 512.0
    return energy, gauss


def evolve(
    n, a, p, frequency, v, mode, temporal, rule, omega, eta, impulse, progress, sites=()
):
    h = 8.0 / n
    steps = n * temporal
    dt = 4.0 / steps
    d = STENCIL[rule]
    if (
        n % 16
        or not 32 <= n <= 1024
        or temporal not in (1, 2, 4)
        or mode not in MODES
        or not 0 < v <= 1
        or sqrt(3) * (1 + 4 * d) * dt / h >= 1
    ):
        raise ValueError("Invalid grid or unstable Courant factor")
    if mode != "flexible":
        omega = eta = 0.0
    theta = np.pi * np.arange(n // 2 + 1) / n
    kx = (2 / h) * np.sin(theta) * (1 + 4 * d * np.sin(theta) ** 2)
    perp = np.hypot(kx[:, None], kx[None, :])
    weights = np.full(len(theta), 2.0)
    weights[0] = weights[-1] = 1.0
    probes = (
        np.cos(theta * n / 2),
        np.cos(theta * (3 * n / 8)),
        np.cos(theta),
        np.sin(theta * n / 2),
        np.sin(theta * (3 * n / 8)),
    )
    if any(not (x / h).is_integer() or not 1 < x < 2.5 for x in sites):
        raise ValueError("Use diagonal receiver locations on lattice nodes")
    phases = np.outer(2 * np.asarray(sites) / h, theta)
    far = np.stack((np.cos(phases), np.sin(phases)), axis=1)
    pol = profile(n, a, p)
    if mode == "unsupported":
        src = pol.copy()
    else:
        wide = profile(n, 1.0, p)
        src = pol - wide
    if mode == "flexible":
        aux = profile(n, SHELL, p)
        aux -= wide
        aux *= solve.B * kx[:, None, None]
    else:
        aux = np.zeros_like(pol)
    if mode != "unsupported":
        del wide
    pol *= solve.G
    src *= solve.B * kx[:, None, None]
    state = tuple(np.zeros_like(pol) for _ in range(5))
    args = state, pol, src, aux, kx, perp, weights
    velocity = impulse
    q = u = du = force = back = external = defect = constraint = 0.0
    record = np.zeros((7 + 2 * len(sites), steps + 1))
    for j in range(1, steps + 1):
        prev = velocity
        spring = omega**2 * (u - eta * q)
        velocity += dt * (
            -(frequency**2) * q + eta * spring + (0.0 if mode == "driven" else force)
        )
        du += dt * (-spring + back)
        if mode == "driven":
            external -= dt * force * (velocity + prev) / 2
        force, back, *observed = advance(
            *args, probes, dt, v * v, q, u, velocity, du, far, record[7:, j]
        )
        oldq, oldu = q, u
        q += velocity * dt
        u += du * dt
        record[:7, j] = (q, *observed, u)
        if j % (steps // 4) == 0:
            field, div = balance(*args, dt, v * v, q, u, velocity, du)
            material = (
                velocity**2
                + du**2
                + frequency**2 * q * oldq
                + omega**2 * (u - eta * q) * (oldu - eta * oldq)
            )
            defect = max(defect, abs((field + material - impulse**2) / 2 - external))
            constraint = max(constraint, div)
        if progress and j % max(1, steps // 64) == 0:
            progress(j, steps, "time steps")
    if (
        not np.isfinite(record).all()
        or not np.isfinite([external, defect, constraint]).all()
    ):
        raise ValueError("Nonfinite modal result")
    return record, defect, constraint, external


def prediction(t, q, u, a, p, v, mode):
    y = solve.reference(t, q, a, p, v, mode)
    if mode == "flexible":
        z = solve.reference(t, u, SHELL, p, v, "supported")
        for k in ("clock", "slant_clock"):
            y[k] += z[k]
    return y


def run(
    n,
    a,
    p,
    frequency,
    v,
    mode,
    temporal,
    rule,
    omega=5.0,
    eta=-0.5,
    impulse=1.0,
    progress=None,
    sites=(),
):
    raw, energy, gauss, external = evolve(
        n,
        a,
        p,
        frequency,
        v,
        mode,
        temporal,
        rule,
        omega,
        eta,
        impulse,
        progress,
        sites,
    )
    t = np.linspace(0, 4, n * temporal + 1)
    q, u = raw[0], raw[6]
    fields = dict(zip(solve.SENSORS, raw[1:6]))
    ref = prediction(t, q, u, a, p, v, mode)
    alt = prediction(t, q, u, a, p, 0.8 if v == 1 else 1.0, mode)
    instant = solve.instant(q, mode)
    residuals = {k: x - ref[k] for k, x in fields.items()}

    def errors(y):
        return {k: peak(x - y[k]) for k, x in fields.items()}

    peaks = {k: peak(x) for k, x in ref.items()}
    early = {}
    for k, x in fields.items():
        r = 1.5 * sqrt(2) if k in ("oblique", "slant_clock") else 2.0
        clock = "clock" in k
        size = 1.0 if clock and mode != "unsupported" else a
        early[k] = peak(x[t < (r - size) / (v if clock else 1.0)])
    charge, dipole = moments(8 / n, a, p, mode == "unsupported", STENCIL[rule])
    extra, other = (
        moments(8 / n, SHELL, p, False, STENCIL[rule])
        if mode == "flexible"
        else (0.0, 0.0)
    )
    result = dict(
        steps=n * temporal,
        dt=float(t[1]),
        energy_error=energy,
        gauss=gauss,
        external_work=external,
        mass_dipole=dipole,
        static_charge=charge,
        support_charge=extra,
        support_dipole=other,
        peaks=peaks,
        errors=errors(ref),
        relative={k: peak(x) / peaks[k] for k, x in residuals.items()},
        instant_error=errors(instant),
        wrong_speed_error=errors(alt),
        early=early,
        clock_integral=float(t[1] * (fields["clock"].sum() - fields["clock"][-1] / 2)),
        traces={k: x.tolist() for k, x in dict(fields, q=q, u=u).items()},
        residuals={k: x.tolist() for k, x in residuals.items()},
    )
    if sites:
        result["sites"] = raw[7:].reshape(len(sites), 2, -1).tolist()
    return result
