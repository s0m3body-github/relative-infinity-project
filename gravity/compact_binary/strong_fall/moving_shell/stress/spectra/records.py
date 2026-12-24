"""Offline replay of the VLT-calibrated clock and the Gaia geometric test."""

import csv
import json
from functools import cache
from itertools import product
from math import exp
from pathlib import Path

from simulator.comparison import Reading, paired_report
from .. import optical, records as binary
from ...kick import radiation
from . import geometry

HERE = Path(__file__).parent
GAIA = "https://gaia.aip.de/metadata/gaiadr4/gaia_source/"
WARWICK = (
    "https://warwick.ac.uk/fac/sci/physics/research/astro/people/tremblay/modelgrids/"
)
TRACK = "https://doi.org/10.26093/cds/vizier.35570019"


@cache
def fits():
    return json.loads((HERE / "results" / "fits.json").read_text())


@cache
def galactic_table():
    with (HERE / "results" / "galaxy.csv").open() as f:
        reader = csv.reader(f)
        next(reader)
        return tuple(tuple(map(float, row)) for row in reader)


def decay_report(scalar, fit=None):
    fit = fits() if fit is None else fit
    primary = fit["primary"]
    v = optical.velocities()
    q = v["ratio"]
    dq = v["ratio_sd"]
    lo, hi = fit["mass_contours"]["-2"][0]["mass"], fit["mass_contours"]["2"][1]["mass"]
    factor = float(radiation.circular_fraction()) if scalar else binary.relative_power()
    _, obs, timing = binary.chime_band()
    timing = list(map(float, timing))

    def score(law, scale):
        def calc(m, r):
            return scale * law(binary.PDAYS, str(m), str(r))

        # The positive mass and ratio both increase the magnitude of the loss.
        return binary.band_score(
            calc(primary["mass"], q),
            [calc(hi, q + 2 * dq), calc(lo, q - 2 * dq)],
            timing,
        )

    ref = score(binary.standard, 1)
    if scalar:
        # Use the scalar calculation's own independently normalized finite angular average.
        trial = score(scalar_rate, 1)
    else:
        trial = score(binary.material, 1)
    result = paired_report(
        "j0348-spectrum-scalar-decay" if scalar else "j0348-spectrum-decay",
        binary.CHIME,
        "Intersect the corrected radio band at two errors and nuisance allowances using the joint Balmer profile, two local stellar-table errors and two velocity-ratio errors.",
        "Circular GR quadrupole with the same VLT profiles, evolutionary masses and velocity ratio",
        "fs/s orbital period derivative",
        [Reading("Combined radio timing, journal external correction", float(obs), 7)],
        trial,
        ref,
        family="General relativity",
    )
    result.update(
        radiation_fraction=factor,
        atmospheric_mass_solar=primary["mass"],
        mass_range=[lo, hi],
        measured_ratio=[q, dq],
        spectral_witness=fit["witness"],
        directional_joint_likelihood=fit["radio_fit"],
        paired_deletion_decay_sd=fit["delete_one"]["sd"][-1],
        sources=[
            binary.VLT,
            WARWICK,
            "https://arxiv.org/abs/1507.01927",
            TRACK,
            binary.CHIME,
        ],
    )
    return result


def scalar_rate(days, mass, q):
    return radiation.midpoint(radiation.scalar_decay(days, mass, q) * binary.FS)


def scalar_report():
    return decay_report(True)


def directional_report():
    return decay_report(False)


def parallax_report(fit=None, table=None):
    fit = fits() if fit is None else fit
    g = fit["primary"]["physical_log_g"]
    theta = fit["photometry"]["forced"]["radius_uas"]
    v = optical.velocities()
    q = v["ratio"]
    dq = v["ratio_sd"]
    ast = fit["gaia"]
    observed, sd = ast["parallax"], ast["parallax_error"]
    table = galactic_table() if table is None else table

    def score(law, scale):
        base = geometry.forecast(scale, q, g, theta, -217.0, table, law=law)
        vals = []
        for sg, sq, st, sm, variant in product(
            (-1, 1), (-1, 1), (-1, 1), (-1, 1), ("nominal", "sun-height", "piffl")
        ):
            values = geometry.forecast(
                scale,
                q + sq * 2 * dq,
                g,
                theta * exp(sg * 2 * fit["geo_log_se"]),
                -217 + st * (14 + 0.46),
                table,
                variant,
                law,
                mu=(geometry.MU[0] + sm * 0.14, geometry.MU[1] + sm * 0.48),
            )
            vals.append(values["parallax_mas"])
        return base, binary.band_score(
            base["parallax_mas"],
            (min(vals), max(vals)),
            (observed - 2 * sd, observed + 2 * sd),
        )

    sc, trial = score(scalar_rate, 1.0)
    tensor, ref = score(binary.standard, 1.0)
    result = paired_report(
        "j0348-geometric-parallax",
        GAIA,
        "Compare the parallax predicted from the apparent radio decay, atmospheric gravity and angular radius with the signed Gaia DR4 measurement at two errors.",
        "Circular GR quadrupole inverted on the same apparent timing, proper motion and photometry",
        "mas parallax",
        [Reading("Gaia DR4 3273288485744249344", observed, sd)],
        trial,
        ref,
        family="General relativity",
    )
    result.update(
        scalar_solution=sc,
        tensor_solution=tensor,
        gaia_radio_motion_sensitivity=fit["gaia_radio_motion"],
        catalogue_tentative_bias_mas=ast["tentative_parallax_bias"],
        reddening_law_sensitivity={
            k: geometry.forecast(
                1, q, g, fit["photometry"][k]["radius_uas"], -217.0, table
            )["parallax_mas"]
            for k in ("rv_2.5", "rv_3.7")
        },
        sources=[
            binary.CHIME,
            binary.VLT,
            WARWICK,
            "https://catalogs.mast.stsci.edu/panstarrs/",
            "https://skyserver.sdss.org/dr18/",
            "https://arxiv.org/abs/1608.00971",
            GAIA,
        ],
    )
    return result
