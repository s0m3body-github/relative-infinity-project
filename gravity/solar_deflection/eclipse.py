"""First-order solar optics and a re-reduction of the 1919 Sobral 4-inch plates."""

import csv
from fractions import Fraction as F
from math import degrees
from pathlib import Path
from statistics import mean

from gravity.qs_vir_redshift.prediction import C, GM, RS  # km, seconds, nominal Sun
from gravity.static_fields.finite_gravity import rational
from quantum.electron_current.field_analysis import dot, solve

DATA = Path(__file__).with_name("data")


def ppn_limb(gamma):
    """Outward limb coefficient in radians from the two slopes of the optical index."""
    return 2 * (1 + rational(gamma)) * GM / (C**2 * RS)


def schwarzschild_limb():
    """Leading asymptotic scattering angle from the Schwarzschild null orbit."""
    mass_length = GM / C**2
    return 4 * mass_length / RS


def shift_arcsec(limb_radians, impact_solar_radii=1):
    """Convert the exact leading angular shift at a visible impact parameter for display."""
    impact = rational(impact_solar_radii)
    if impact < 1:
        raise ValueError("A visible background star must lie at or outside the solar limb.")
    return 3600 * degrees(rational(limb_radians) / impact)


def read_table(filename):
    with (DATA / filename).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def sobral_refit(*, published_totals=False):
    """Solve §19 using Table II readings or the authors' independently printed totals."""
    stars = read_table("sobral_4inch_stars.csv")
    plates = {}
    for row in read_table("sobral_4inch_plates.csv"):
        plate = plates.setdefault((row["series"], row["plate"]), {})
        star = row["star"]
        if star in plate:
            raise ValueError("Duplicate star on a Sobral plate.")
        plate[star] = (F(row["dx_turns"]), F(row["dy_turns"]))

    star_ids = [s["star"] for s in stars]
    expected_stars = set(star_ids)
    if any(plate.keys() != expected_stars for plate in plates.values()):
        raise ValueError("The Sobral design and each plate must contain the same stars.")

    # Each plate has its own offset and affine terms. The final column is the
    # unit deflection pattern in this axis, normalized at 50 arcminutes.
    totals = {}
    if published_totals:
        totals = {(r["series"], r["plate"]): r for r in read_table("sobral_normal_totals.csv")}

    def fit_axis(axis, coefficient, total_fields):
        design = [
            (F(1), F(s["x_50arcmin"]), F(s["y_50arcmin"]), F(s[coefficient]))
            for s in stars
        ]
        columns = list(zip(*design))
        normal = [[dot(left, right) for right in columns] for left in columns]
        if published_totals:
            rhs = [[F(totals[key][field]) for key in plates] for field in total_fields]
        else:
            measures = [[plate[star][axis] for star in star_ids] for plate in plates.values()]
            rhs = [[dot(column, values) for values in measures] for column in columns]
        return solve(normal, rhs)[-1]

    right_ascension = fit_axis(0, "ex", ("sum_dx", "sum_x_dx", "sum_y_dx", "sum_ex_dx"))
    declination = fit_axis(1, "ey", ("sum_dy", "sum_x_dy", "sum_y_dy", "sum_ey_dy"))
    by_plate = list(zip(plates, right_ascension, declination, strict=True))
    eclipse = [(ra, dec) for (kind, _), ra, dec in by_plate if kind == "eclipse"]
    comparison = [(ra, dec) for (kind, _), ra, dec in by_plate if kind == "comparison"]
    # Micrometer turns -> arcseconds at 50 arcminutes -> arcseconds at the limb.
    to_limb = F("6.25") * 50 / F("15.8")
    eclipse_ra, eclipse_dec = zip(*eclipse)
    compare_ra, compare_dec = zip(*comparison)
    ra = to_limb * (mean(eclipse_ra) - mean(compare_ra))
    dec = to_limb * (mean(eclipse_dec) - mean(compare_dec))
    return {
        "stars": len(stars),
        "eclipse_plates": len(eclipse),
        "comparison_exposures": len(comparison),
        "ra_arcsec": float(ra),
        "dec_arcsec": float(dec),
        "limb_arcsec": float((ra + 2 * dec) / 3),
        "exposure_coefficients": [
            {"series": kind, "plate": name, "ra_turns_at_50arcmin": float(x),
             "dec_turns_at_50arcmin": float(y)}
            for (kind, name), x, y in by_plate
        ],
    }
