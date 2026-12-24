"""Finite extent of the weak solar bending contribution at a specified angular precision."""

from fractions import Fraction as F
from math import isqrt, sqrt
from statistics import fmean

from gravity.solar_deflection import eclipse
from gravity.static_fields.compare_static_gravity import root_bounds
from gravity.static_fields.finite_gravity import rational


def extent(relative_error):
    """Smallest integer N with N/sqrt(1+N²) >= 1-relative_error, by integer comparison."""
    delta = rational(relative_error)
    if not 0 < delta < 1:
        raise ValueError(
            "Specify a relative angular error strictly between zero and one"
        )
    target = (1 - delta) ** 2 / (delta * (2 - delta))
    n = isqrt(target.numerator // target.denominator)
    return n + int(n * n < target)


def ray_fraction(incoming, outgoing):
    """Fractions of the projected ray length on each side in units of impact parameter."""
    low = high = F(0)
    for distance in map(rational, (incoming, outgoing)):
        if distance < 0:
            raise ValueError(
                "Each endpoint lies on its respective side of closest approach"
            )
        root_lo, root_hi = root_bounds(1 + distance**2, 10**18)
        low += distance / (2 * root_hi)
        high += distance / (2 * root_lo)
    return low, high


def cutoff_response(impact, radius):
    """Bending fraction when the physical solar force vanishes beyond a fixed radius."""
    b, radius = map(rational, (impact, radius))
    if min(b, radius) <= 0:
        raise ValueError("Specify positive impact parameter and cutoff radius")
    if b >= radius:
        return F(0), F(0)
    return root_bounds(1 - (b / radius) ** 2, 10**18)


def eclipse_records():
    n = extent(F(1, 200))
    frac = ray_fraction(n, n)
    limb = eclipse.ppn_limb(1)
    standard = eclipse.schwarzschild_limb()
    window = limb * sum(frac) / 2
    stars = eclipse.read_table("bruns_2017_stars.csv")
    points, rms = [], {}
    for method, field in [
        ("MaxIm DL", "maxim_dl_arcsec"),
        ("Astrometrica", "astrometrica_arcsec"),
    ]:
        group = []
        for row in stars:
            impact, observed = row["impact_solar_radii"], float(row[field])
            h, s, half = (
                eclipse.shift_arcsec(value, impact)
                for value in (window, standard, limb / 2)
            )
            fixed = eclipse.shift_arcsec(
                limb * sum(cutoff_response(impact, 10)) / 2, impact
            )
            scale_term = eclipse.shift_arcsec(limb) * float(impact) / 200
            group.append(
                dict(
                    fixed_radius=fixed,
                    fixed_plus_linear_scale=fixed + scale_term,
                    method=method,
                    star=row["star"],
                    impact_solar_radii=impact,
                    observed_arcsec=observed,
                    window=h,
                    standard=s,
                    half=half,
                    window_minus_observed=h - observed,
                    standard_minus_observed=s - observed,
                    window_minus_standard=h - s,
                )
            )
        rms[method] = {
            key: sqrt(fmean((p[key] - p["observed_arcsec"]) ** 2 for p in group))
            for key in (
                "window",
                "standard",
                "half",
                "fixed_radius",
                "fixed_plus_linear_scale",
            )
        }
        points.extend(group)
    return dict(
        extent_in_impact_radii=n,
        window_limb_arcsec=eclipse.shift_arcsec(window),
        full_limb_arcsec=eclipse.shift_arcsec(standard),
        max_star_change_arcsec=max(abs(p["window_minus_standard"]) for p in points),
        rms=rms,
        star_rows=points,
        fixed_radius_control={
            "radius_solar": 10,
            "max_change_arcsec": max(p["standard"] - p["fixed_radius"] for p in points),
            "max_after_linear_scale_arcsec": max(
                p["standard"] - p["fixed_plus_linear_scale"] for p in points
            ),
        },
    )
