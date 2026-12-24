"""Volume-preserving Roche surface and the gravity sampled by visible starlight."""

from functools import lru_cache
import numpy as np


@lru_cache(maxsize=12)
def quadrature(order):
    z, w = np.polynomial.legendre.leggauss(order)
    az = (np.arange(2 * order) + 0.5) * np.pi / order
    z, az = np.broadcast_arrays(z[:, None], az[None, :])
    rad = np.sqrt(1 - z * z)
    direction = np.column_stack(
        ((rad * np.cos(az)).ravel(), (rad * np.sin(az)).ravel(), z.ravel())
    )
    return direction, np.repeat(w / (4 * order), 2 * order)


def field(r, d, q):
    x, y, z = (r[:, None] * d).T
    sep = np.sqrt((x - 1) ** 2 + y * y + z * z)
    omega = 1 + q
    phi = -1 / r - q / sep - omega * ((x - q / omega) ** 2 + y * y) / 2
    grad = (
        d / r[:, None] ** 2
        + q * np.column_stack((x - 1, y, z)) / sep[:, None] ** 3
        - omega * np.column_stack((x - q / omega, y, np.zeros_like(z)))
    )
    return phi, grad


@lru_cache(maxsize=256)
def elements(r1, q, order):
    d, w = quadrature(order)
    r = np.full(len(w), r1)
    level = w @ field(r, d, q)[0]
    for _ in range(10):
        phi, grad = field(r, d, q)
        radial = np.sum(grad * d, axis=1)
        if np.any(radial <= 0):
            raise ValueError("Surface crosses its Roche lobe")
        # Linearized volume and equipotential constraints share one unknown level.
        delta_level = (
            r1**3 - w @ r**3 + w @ (3 * r**2 * (phi - level) / radial)
        ) / (w @ (3 * r**2 / radial))
        delta = (delta_level + level - phi) / radial
        r += delta
        level += delta_level
        if np.max(abs(delta)) < 1e-12:
            break
    phi, grad = field(r, d, q)
    if max(abs(phi - level)) > 1e-8 or abs(w @ r**3 / r1**3 - 1) > 1e-8:
        raise ArithmeticError("Roche volume or potential failed to converge")
    gravity = np.linalg.norm(grad, axis=1)
    normal = grad / gravity[:, None]
    area = w * r**2 / np.sum(normal * d, axis=1)
    return d, w, r, gravity, normal, area


@lru_cache(maxsize=256)
def calibration(
    r1, q, incl, order=12, r2=0.0, darkening=0.36, phase_count=None, trace=False
):
    d, w, r, gravity, normal, area = elements(r1, q, order)
    phase_count = phase_count or 2 * order
    theta = (np.arange(phase_count) + 0.5) * 2 * np.pi / phase_count
    inc = np.deg2rad(incl)
    view = np.stack(
        (
            np.sin(inc) * np.cos(theta),
            np.sin(inc) * np.sin(theta),
            np.full(len(theta), np.cos(inc)),
        ),
        axis=1,
    )
    mu = np.maximum(normal @ view.T, 0)
    relative = gravity * r1**2
    intensity = 1 + 0.106 * (1 - mu) - 0.730 * (1 - np.sqrt(mu))
    weight = area[:, None] * relative[:, None] ** darkening * intensity * mu
    if r2:
        companion = np.array([1.0, 0.0, 0.0]) - r[:, None] * d
        front = companion @ view.T
        distance_sq = np.sum(companion * companion, axis=1)[:, None] - front**2
        weight[(front > 0) & (distance_sq < r2**2)] = 0
    weights = weight.sum(axis=1)
    result = dict(
        log_shift=float(weights @ np.log10(relative) / sum(weights)),
        gravity_ratio_extrema=[float(relative.min()), float(relative.max())],
        min_radius=float(r.min()),
        max_radius=float(r.max()),
        volume_ratio=float(w @ r**3 / r1**3),
        gauss_flux=float(area @ gravity),
        gauss_exact=1 - 2 * (1 + q) * r1**3 / 3,
    )
    if trace:
        result.update(
            phase=(theta / (2 * np.pi)).tolist(),
            weight=weight.sum(axis=0).tolist(),
            logg_moment=(np.log10(relative) @ weight).tolist(),
            temperature_moment=(relative ** (darkening / 4) @ weight).tolist(),
        )
    return result


if __name__ == "__main__":
    import argparse
    import json
    from pathlib import Path
    from ..orbit import early_clock
    from .physical import log_gravity

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    optical = json.loads(
        (
            Path(__file__).parent.parent / "quadrature/results/roche-geometry.json"
        ).read_text()
    )["trials"]["331.1"]["optical"]
    r1, r2, inc = optical["theta"][:3]
    q = optical["theta"][9] / optical["k2"]
    records = [
        dict(order=n, **calibration(r1, q, inc, n, r2, phase_count=4 * n))
        for n in (8, 12, 18, 24, 32)
    ]
    (out / "surface-check.json").write_text(
        json.dumps(
            dict(
                r1=r1,
                r2=r2,
                q=q,
                inclination=inc,
                volume_logg=log_gravity(optical["k2"], early_clock()[1], r1, inc),
                refinements=records,
            ),
            indent=2,
        )
        + "\n"
    )
