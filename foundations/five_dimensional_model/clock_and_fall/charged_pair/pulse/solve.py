"""Small-signal Maxwell and scalar pulse in a periodic cube. Empty c = 1."""

from math import gamma, pi, sqrt
import numpy as np
from numba import njit

G, B = 0.75, 0.5
SENSORS = ("axial", "transverse", "oblique", "clock", "slant_clock")


def kernel(t, r, a, p, v, q, past):
    """Convolve the exact radial Green kernel and its derivatives with linear q.

    Integrate every lag bin separately. Ten Gauss nodes integrate all the
    polynomial products here, including partial support at either end.
    """
    dt = t[1] - t[0]
    nodes, weights = np.polynomial.legendre.leggauss(10)
    norm = gamma(p + 2.5) / (4 * pi * a * sqrt(pi) * gamma(p + 2))
    lag = np.arange(int(np.ceil((r + a) / (v * dt))))
    ell = v * dt
    lo = np.maximum(lag * ell, r - a)
    hi = np.maximum(lo, np.minimum((lag + 1) * ell, r + a))
    delta = (hi - lo)[:, None] / 2
    distance = lo[:, None] + (nodes + 1) * delta
    x = (distance - r) / a
    w = np.maximum(1 - x * x, 0.0)
    part = distance / ell - lag[:, None]
    result = []
    for val in (
        w ** (p + 1),
        -2 * (p + 1) * x * w**p / a,
        2 * (p + 1) * w ** (p - 1) * ((2 * p + 1) * x * x - 1) / a**2,
    ):
        weighted = norm * delta * weights * val
        bins = np.zeros(len(lag) + 1)
        bins[:-1] = np.sum(weighted * (1 - part), axis=1)
        bins[1:] += np.sum(weighted * part, axis=1)
        initial = q[0] if past else 0
        result.append(np.convolve(q - initial, bins)[: len(q)] + initial * bins.sum())
    radial = -result[0] / r**2 - result[1] / r
    return radial, v * v * result[2] / r


def reference(t, q, a, p, v, mode, constant_past=False):
    """Retarded continuum response evaluated independently from recorded motion."""
    records = {}
    for axis, clock, r, cosine in (
        ("axial", "clock", 2.0, 1.0),
        ("oblique", "slant_clock", 1.5 * sqrt(2), 1 / sqrt(2)),
    ):
        dr, tt = kernel(t, r, a, p, 1, q, constant_past)
        records[axis] = G * ((cosine**2 - 1) * tt + (1 - 3 * cosine**2) * dr / r)
        if axis == "axial":
            records["transverse"] = G * (dr / r - tt)
        d = dr if v == 1 else kernel(t, r, a, p, v, q, constant_past)[0]
        if mode != "unsupported":
            d = d - kernel(t, r, 1.0, p, v, q, constant_past)[0]
        records[clock] = B * cosine * d
    return records


def instant(q, mode):
    m = float(mode == "unsupported")
    r = 1.5 * sqrt(2)
    return dict(
        axial=2 * G * q / (4 * pi * 8),
        transverse=-G * q / (4 * pi * 8),
        oblique=0.5 * G * q / (4 * pi * r**3),
        clock=-m * B * q / (4 * pi * 4),
        slant_clock=-m * B * q / (4 * pi * r * r * sqrt(2)),
    )


def profiles(h, a, p, mode):
    width = int(np.ceil(1 / h)) + 1
    x, y, z = np.ogrid[-width : width + 1, -width : width + 1, -width : width + 1]
    radius2 = h * h * ((x + 0.5) ** 2 + y * y + z * z)

    def density(rad):
        profile = np.maximum(0.0, 1 - radius2 / rad**2) ** p
        return profile / (profile.sum() * h**3)

    core = density(a)
    transport = core if mode == "unsupported" else core - density(1.0)
    source = (np.roll(transport, 1, axis=0) - transport) / h
    return (
        G * core,
        B * source,
        float((source * x * h).sum() * h**3),
        float(source.sum() * h**3),
    )


@njit
def kick(ex, ey, ez, bx, by, bz, phi, mom, h, dt):
    # Forward curl on faces, 7-point scalar Laplacian on clock nodes.
    n = len(ex)
    f = dt / h
    l = f / h
    for i in range(n):
        ip = 0 if i == n - 1 else i + 1
        for j in range(n):
            jp = 0 if j == n - 1 else j + 1
            for k in range(n):
                kp = 0 if k == n - 1 else k + 1
                bx[i, j, k] -= f * (
                    ez[i, jp, k] - ez[i, j, k] - ey[i, j, kp] + ey[i, j, k]
                )
                by[i, j, k] -= f * (
                    ex[i, j, kp] - ex[i, j, k] - ez[ip, j, k] + ez[i, j, k]
                )
                bz[i, j, k] -= f * (
                    ey[ip, j, k] - ey[i, j, k] - ex[i, jp, k] + ex[i, j, k]
                )
                mom[i, j, k] += l * (
                    phi[ip, j, k]
                    + phi[i - 1, j, k]
                    + phi[i, jp, k]
                    + phi[i, j - 1, k]
                    + phi[i, j, kp]
                    + phi[i, j, k - 1]
                    - 6 * phi[i, j, k]
                )


@njit
def drift(ex, ey, ez, bx, by, bz, phi, mom, h, dt, v2):
    # Adjoint curl on edges.
    n = len(ex)
    f = dt / h
    for i in range(n):
        for j in range(n):
            for k in range(n):
                ex[i, j, k] += f * (
                    bz[i, j, k] - bz[i, j - 1, k] - by[i, j, k] + by[i, j, k - 1]
                )
                ey[i, j, k] += f * (
                    bx[i, j, k] - bx[i, j, k - 1] - bz[i, j, k] + bz[i - 1, j, k]
                )
                ez[i, j, k] += f * (
                    by[i, j, k] - by[i - 1, j, k] - bx[i, j, k] + bx[i, j - 1, k]
                )
                phi[i, j, k] += dt * v2 * mom[i, j, k]


@njit
def balance(
    ex,
    ey,
    ez,
    bx,
    by,
    bz,
    phi,
    mom,
    h,
    dt,
    v2,
    q,
    velocity,
    frequency,
    polar,
    source,
    external,
):
    # Exact leapfrog invariant at the midpoint of the last drift. Reconstruct
    # the previous E and phi by reversing that drift. No second volume copy.
    n = len(ex)
    offset = (n - len(polar) + 1) // 2
    power = 0.0
    gauss = 0.0
    f = dt / h
    for i in range(n):
        for j in range(n):
            for k in range(n):
                x, y, z = i - offset, j - offset, k - offset
                e = rho = dpolar = 0.0
                if 0 <= x < len(polar) and 0 <= y < len(polar) and 0 <= z < len(polar):
                    e = polar[x, y, z]
                    rho = source[x, y, z]
                    dpolar = (e - polar[x - 1, y, z]) * q
                gauss = max(
                    gauss,
                    abs(
                        ex[i, j, k]
                        - ex[i - 1, j, k]
                        + dpolar
                        + ey[i, j, k]
                        - ey[i, j - 1, k]
                        + ez[i, j, k]
                        - ez[i, j, k - 1]
                    )
                    / h,
                )
                ux = (
                    ex[i, j, k]
                    - f
                    * (bz[i, j, k] - bz[i, j - 1, k] - by[i, j, k] + by[i, j, k - 1])
                    + dt * velocity * e
                )
                uy = ey[i, j, k] - f * (
                    bx[i, j, k] - bx[i, j, k - 1] - bz[i, j, k] + bz[i - 1, j, k]
                )
                uz = ez[i, j, k] - f * (
                    by[i, j, k] - by[i - 1, j, k] - bx[i, j, k] + bx[i, j - 1, k]
                )
                phi_old = phi[i, j, k] - dt * v2 * mom[i, j, k]
                gx = phi[i, j, k] - phi[i - 1, j, k]
                gy = phi[i, j, k] - phi[i, j - 1, k]
                gz = phi[i, j, k] - phi[i, j, k - 1]
                grad = (
                    gx * (gx - dt * v2 * (mom[i, j, k] - mom[i - 1, j, k]))
                    + gy * (gy - dt * v2 * (mom[i, j, k] - mom[i, j - 1, k]))
                    + gz * (gz - dt * v2 * (mom[i, j, k] - mom[i, j, k - 1]))
                ) / h**2
                power += (
                    ex[i, j, k] * ux
                    + ey[i, j, k] * uy
                    + ez[i, j, k] * uz
                    + bx[i, j, k] ** 2
                    + by[i, j, k] ** 2
                    + bz[i, j, k] ** 2
                    + v2 * mom[i, j, k] ** 2
                    + grad
                    - rho * (phi_old * q + phi[i, j, k] * (q - dt * velocity))
                )
    total = 0.5 * (power * h**3 + velocity**2 + frequency**2 * q * (q - dt * velocity))
    return total - external, gauss


@njit
def interaction(ex, phi, mom, polar, source, offset, q, dt, h):
    force = 0.0
    for u in range(len(polar)):
        i = u + offset
        for w in range(len(polar)):
            j = w + offset
            for l in range(len(polar)):
                k = l + offset
                force += ex[i, j, k] * polar[u, w, l] + phi[i, j, k] * source[u, w, l]
                mom[i, j, k] += dt * q * source[u, w, l]
    return force * h**3


@njit
def current(ex, polar, offset, velocity, dt):
    for u in range(len(polar)):
        for w in range(len(polar)):
            for l in range(len(polar)):
                ex[u + offset, w + offset, l + offset] -= dt * velocity * polar[u, w, l]


def evolve(n, h, dt, steps, polar, source, frequency, v, driven, impulse, progress):
    fields = np.zeros((8, n, n, n))
    ex, ey, ez, bx, by, bz, phi, mom = (
        fields[0],
        fields[1],
        fields[2],
        fields[3],
        fields[4],
        fields[5],
        fields[6],
        fields[7],
    )
    m = n // 2
    offset = m - len(polar) // 2
    record = np.zeros((6, steps + 1))
    axis = m + n // 4
    diag = m + 3 * n // 16
    velocity = impulse
    q = external = defect = constraint = 0.0
    for step in range(1, steps + 1):
        previous = velocity
        kick(ex, ey, ez, bx, by, bz, phi, mom, h, dt)
        force = interaction(ex, phi, mom, polar, source, offset, q, dt, h)
        velocity += dt * ((0.0 if driven else force) - frequency**2 * q)
        if driven:
            external -= dt * force * (previous + velocity) / 2
        drift(ex, ey, ez, bx, by, bz, phi, mom, h, dt, v * v)
        q += velocity * dt
        current(ex, polar, offset, velocity, dt)
        record[0, step] = q
        record[1, step] = (ex[axis, m, m] + ex[axis - 1, m, m]) / 2
        record[2, step] = (ex[m, axis, m] + ex[m - 1, axis, m]) / 2
        record[3, step] = (ex[diag, diag, m] + ex[diag - 1, diag, m]) / 2
        record[4, step] = -phi[axis, m, m]
        record[5, step] = -phi[diag, diag, m]
        if progress and step % max(steps // 64, 1) == 0:
            progress(step, steps, "time steps")
        if step % (steps // 4) == 0:
            net, err = balance(
                ex,
                ey,
                ez,
                bx,
                by,
                bz,
                phi,
                mom,
                h,
                dt,
                v * v,
                q,
                velocity,
                frequency,
                polar,
                source,
                external,
            )
            defect = max(defect, abs(net - impulse**2 / 2))
            constraint = max(constraint, err)
    return record, defect, constraint, external


def run(n, a, p, frequency, v, mode, temporal, impulse=1.0, progress=None):
    if (
        n % 16
        or n < 32
        or n > 512
        or mode not in ("supported", "unsupported", "driven")
        or temporal not in (1, 2)
    ):
        raise ValueError("outside the pulse grid")
    h = 8.0 / n
    steps = n * temporal
    dt = 4.0 / steps
    pol, src, mass, charge = profiles(h, a, p, mode)
    raw, energy, gauss, work = evolve(
        n,
        h,
        dt,
        steps,
        pol,
        src,
        float(frequency),
        float(v),
        mode == "driven",
        float(impulse),
        progress,
    )
    t = np.arange(steps + 1) * dt
    q = raw[0]
    fields = dict(zip(SENSORS, raw[1:]))
    predicted = reference(t, q, a, p, v, mode)
    wrong = reference(t, q, a, p, 1.0 if v != 1 else 0.8, mode)
    static = instant(q, mode)

    def peak(x):
        return float(np.max(np.abs(x)))

    def errors(against):
        return {k: peak(fields[k] - against[k]) for k in SENSORS}

    peaks = {k: peak(predicted[k]) for k in SENSORS}
    early = {}
    for k in SENSORS:
        r = 1.5 * sqrt(2) if k in ("oblique", "slant_clock") else 2.0
        scalar = "clock" in k
        size = 1.0 if scalar and mode != "unsupported" else a
        early[k] = peak(fields[k][t < (r - size) / (v if scalar else 1.0)])
    err = errors(predicted)
    if not np.isfinite(raw).all() or not np.isfinite([energy, gauss, work]).all():
        raise ArithmeticError("nonfinite lattice evolution")
    clock = fields["clock"]
    return dict(
        steps=steps,
        dt=dt,
        gauss=gauss,
        energy_error=energy,
        external_work=work,
        mass_dipole=mass,
        static_charge=charge,
        peaks=peaks,
        errors=err,
        early=early,
        relative={k: err[k] / peaks[k] if peaks[k] else None for k in SENSORS},
        instant_error=errors(static),
        wrong_speed_error=errors(wrong),
        clock_integral=float(dt * (clock.sum() - 0.5 * clock[-1])),
        traces={k: r.tolist() for k, r in dict(fields, q=q).items()},
        residuals={k: (fields[k] - predicted[k]).tolist() for k in SENSORS},
    )
