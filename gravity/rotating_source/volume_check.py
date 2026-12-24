"""Independent direct Newtonian integration over the two rigid bodies (NumPy)."""

from math import asin, cos, pi, sin
from .model import certify, nominal


def direct(h, nodes, power=2):
    import numpy as np
    from numpy.polynomial.legendre import leggauss

    s = nominal()
    u, weights = leggauss(nodes)
    radius = float(s.mirror_radius)
    angle = u * asin(float(s.flat_width) / (2 * radius))
    # y=R sin(angle), z=R cos(angle)*u. The strip area has weight cos^2(angle).
    mx, theta, v = np.meshgrid(u * float(s.mirror_length) / 2, angle, u, indexing="ij")
    mirror = np.column_stack(
        (
            mx.ravel(),
            radius * np.sin(theta.ravel()),
            (radius * np.cos(theta) * v).ravel(),
        )
    )
    mw = np.einsum("i,j,k->ijk", weights, weights * np.cos(angle) ** 2, weights).ravel()
    mw /= mw.sum()
    azimuth = np.arange(2 * nodes) * pi / nodes
    r, a, z = np.meshgrid(
        np.sqrt((u + 1) / 2) * float(s.slug_radius),
        azimuth,
        u * float(s.slug_length) / 2,
        indexing="ij",
    )
    slug = np.column_stack(
        ((r * np.cos(a)).ravel(), (r * np.sin(a)).ravel(), z.ravel())
    )
    sw = np.einsum("i,j,k->ijk", weights, np.ones(len(azimuth)), weights).ravel()
    sw /= sw.sum()
    xyz = (slug[:, None, :] - mirror[None, :, :]).reshape(-1, 3)
    weights = (sw[:, None] * mw).ravel()
    angle = float(s.azimuth_deg) * pi / 180
    xyz += [float(s.rho) * cos(angle), float(s.rho) * sin(angle), float(s.z)]
    r = float(s.pair_radius if h == 2 else s.triple_radius)
    phases = np.arange(48) * 2 * pi / 48
    force = []
    for angle in phases:
        x, y = xyz[:, 0] + r * cos(angle), xyz[:, 1] + r * sin(angle)
        kernel = x / (x * x + y * y + xyz[:, 2] ** 2) ** ((power + 1) / 2)
        force.append(np.sum(weights * kernel))
    factor = 2 * h * float(s.G * s.mirror_mass * s.slug_mass) * 1e12
    return factor * np.mean(np.array(force) * np.exp(-1j * h * phases))


if __name__ == "__main__":
    for power in (1, 2, 3):
        for h in (2, 3):
            c = certify(h, 18 if power != 2 else 14, power=power)
            for nodes in (5, 8):
                v = direct(h, nodes, power)
                print(f"p={power}, {h}f, {nodes} nodes per coordinate: {abs(v):.9f} pN")
            for value, (lo, hi) in zip(
                (v.real, v.imag), c.quadratures[-1], strict=True
            ):
                assert (
                    float(lo - c.tail - c.centre_error)
                    < value
                    < float(hi + c.tail + c.centre_error)
                )
