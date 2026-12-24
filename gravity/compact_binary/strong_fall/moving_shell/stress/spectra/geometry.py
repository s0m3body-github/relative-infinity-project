"""One radius, one angle, and the apparent orbital decay along an actual Galactic sightline."""

from bisect import bisect_right
from math import hypot, pi, sqrt
from .. import records

AU = 149597870700.0
GM_SUN = 1.3271244e20
KPC = 3.085677581491367e19
YEAR = 31557600.0
C = 299792458.0
MU = (4.12, 1.12)
PERIOD = float(records.PDAYS) * 86400


def parallax(mass, log_g, theta_uas):
    if mass <= 0 or theta_uas <= 0:
        raise ValueError("Mass and angular radius must be positive")
    radius = sqrt(GM_SUN * mass / (10**log_g / 100))
    return theta_uas * AU / (1000 * radius)


def acceleration(d, table, variant="nominal", mu=MU):
    ds = [r[0] for r in table]
    if not ds[0] <= d <= ds[-1]:
        raise ValueError("Outside the calibrated Galactic sightline")
    j = min(len(ds) - 2, bisect_right(ds, d) - 1)
    w = (d - ds[j]) / (ds[j + 1] - ds[j])

    def value(r):
        return (
            r[1] + r[2]
            if variant == "nominal"
            else r[{"sun-height": 3, "piffl": 4}[variant]]
        )

    gal = (1 - w) * value(table[j]) + w * value(table[j + 1])
    pm = hypot(*mu) * pi / (180 * 3600 * 1000 * YEAR)
    return gal + pm**2 * d * KPC / C * PERIOD * 1.0e15


def forecast(
    scale,
    q,
    log_g,
    theta,
    observed,
    table,
    variant="nominal",
    law=records.material,
    mu=MU,
):
    # Unit-mass normalization is independent of the stellar cooling sequence.
    if q <= 0 or scale <= 0:
        raise ValueError("Use positive mass ratio and positive strength")
    norm = scale * law(records.PDAYS, "1", str(q))

    def apparent(mass):
        p = parallax(mass, log_g, theta)
        return norm * mass ** (5 / 3) + acceleration(1 / p, table, variant, mu)

    lo, hi = 0.075, 0.75
    if not apparent(hi) < observed < apparent(lo):
        raise ValueError("Mass solution outside the bracket")
    for _ in range(55):
        mid = (lo + hi) / 2
        if apparent(mid) > observed:
            lo = mid
        else:
            hi = mid
    mass = (lo + hi) / 2
    p = parallax(mass, log_g, theta)
    return dict(
        mass=mass,
        parallax_mas=p,
        distance_kpc=1 / p,
        external_fs=acceleration(1 / p, table, variant, mu),
    )


def conditioned_astrometry(row):
    # Condition the Gaia (parallax, pmra, pmdec) marginal on radio proper motion.
    # Radio cross-covariance is unreported; leave the unconditioned Gaia result primary.
    p, ep, x, ex, y, ey = [
        float(row[k])
        for k in (
            "parallax",
            "parallax_error",
            "pmra",
            "pmra_error",
            "pmdec",
            "pmdec_error",
        )
    ]
    cx = ep * ex * float(row["parallax_pmra_corr"])
    cy = ep * ey * float(row["parallax_pmdec_corr"])
    xy = ex * ey * float(row["pmra_pmdec_corr"])
    a = ex**2 + 0.07**2
    b = ey**2 + 0.24**2
    det = a * b - xy**2
    wx = (cx * b - cy * xy) / det
    wy = (cy * a - cx * xy) / det
    return p + wx * (MU[0] - x) + wy * (MU[1] - y), sqrt(ep**2 - wx * cx - wy * cy)
