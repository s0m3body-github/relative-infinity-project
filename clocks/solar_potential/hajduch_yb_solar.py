"""Test two local electromagnetic response laws against the PTB E3/E2 ratio."""

import argparse
import csv
from datetime import date, timedelta
from fractions import Fraction as F
from pathlib import Path

from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import decimal, write
from gravity.orbits.finite_frame_dragging import cos_bounds
from gravity.field_equations.hajduch import pi_bounds, static_gr_shell
from clocks.process_rates.hajduch_measured_load import line_fit

HERE = Path(__file__).resolve().parent
RATIO = F("0.932829404530965376")
K = F("-6.95")
MASS_AU = F("1.32712440041279419e20") / (299792458**2 * 149597870700)
PERIHELION = 58121 + F(335, 1440)
YEAR = F("365.259636")
PI_LO, PI_HI = pi_bounds(10**20)
UNIT = 10**18


def read(name):
    with (HERE / (name + ".csv")).open(newline="") as stream:
        return list(csv.DictReader(stream))


def cosine(turns):
    t = turns % 1
    t = min(t, 1 - t)
    if t == F(1, 4):
        return F(0)
    sign = 1
    if t > F(1, 4):
        sign, t = -1, F(1, 2) - t
    lo = cos_bounds(2 * t * PI_HI, 10**20)[0]
    hi = cos_bounds(2 * t * PI_LO, 10**20)[1]
    rounded = F(round((lo + hi) / 2 * 10**14), 10**14)
    assert max(abs(rounded - lo), abs(rounded - hi)) < F(1, 10**14)
    return sign * rounded


def impedance(radius):
    _, ruler, lapse = static_gr_shell(MASS_AU, radius)
    h = ruler * lapse
    assert h == 1 - (MASS_AU / radius) ** 2 / 4
    return h


def check_square_cell(scale, h):
    # Four unit edges around a square. Half-unit currents minimize the Gauss
    # energy of opposite unit charges. The oriented curl has eigenvalue 4
    # in the circulation mode of the edge curl-curl matrix.
    e, b = scale * h, scale / h
    charge_energy = e * sum(i * i for i in (F(1, 2), F(1, 2), -F(1, 2), -F(1, 2))) / 2
    assert charge_energy == scale * h / 2
    step = F(1, 7)
    x = step**2 * e * b  # step^2 times the squared mode frequency / 4
    a = (1 - x) / (1 + x)
    upper = step * e / (1 + x)
    lower = -4 * step * b / (1 + x)
    assert a * a - upper * lower == 1
    assert a == (1 - (step * scale) ** 2) / (1 + (step * scale) ** 2)


def ratio_shift(radius):
    # Constant-log-sensitivity completion. Positive rational h and K=-139/20
    # permit an exact integer-power check of the first-order approximation.
    alpha = impedance(radius) / impedance(F(1))
    approx = 1 + K * (alpha - 1)
    error = F(1, 10**34)
    assert (
        (approx - error) ** 20 * alpha**139 <= 1 <= (approx + error) ** 20 * alpha**139
    )
    return (approx - 1) * UNIT


def fit(rows, cols, response="y"):
    return line_fit(rows, cols, response, "sigma")


def run(output):
    orbit = read("earth_sun")
    distances = {F(r["mjd"]): F(r["range_au"]) for r in orbit if r["role"] == "clock"}
    apses = {r["role"]: F(r["range_au"]) for r in orbit if r["role"] != "clock"}
    amp = (ratio_shift(apses["perihelion"]) - ratio_shift(apses["aphelion"])) / 2
    assert amp > 0
    for radius in apses.values():
        _, ruler, lapse = static_gr_shell(MASS_AU, radius)
        for h in (F(1), ruler * lapse):
            check_square_cell(lapse / ruler, h)
    rows = []
    for r in read("ptb_ratio"):
        t = F(r["mjd"])
        phase = (t - PERIHELION) / YEAR
        shift = ratio_shift(distances[t])
        rows.append(
            dict(
                mjd=t,
                year=(date(1858, 11, 17) + timedelta(days=int(t))).year,
                era=int(t >= 59097),
                phase=phase % 1,
                cos=cosine(phase),
                sin=cosine(phase - F(1, 4)),
                drift=(t - 59097) / YEAR,
                y=(F(r["ratio_offset_e18"]) - 376) / RATIO,
                sigma=F(r["total_e18"]) / RATIO,
                shift=shift,
                shape=shift / amp,
            )
        )
    assert len(rows) == len(distances) == len({r["mjd"] for r in rows})
    # Use rounded templates for the rational normal equations. One unit here
    # is already only 1e-18 in the physical frequency ratio.
    for r in rows:
        for name in ("shift", "shape"):
            r[name] = F(decimal(r[name], 16))
        r["res_fixed"] = r["y"] - r["shift"]

    output.mkdir(parents=True, exist_ok=True)
    fits = []

    def record(name, subset, cols):
        coeff, cov, chi = fit(subset, cols)
        lo, hi = root_bounds(cov[1][1], 10**12)
        err = (lo + hi) / 2
        fits.append(
            [
                name,
                len(subset),
                len(subset) - len(coeff),
                *map(
                    decimal,
                    (
                        coeff[1],
                        err,
                        coeff[1] - F("1.96") * hi,
                        coeff[1] + F("1.96") * hi,
                        chi,
                    ),
                ),
            ]
        )
        return coeff, err, chi

    beta, _, _ = record("annual", rows, ["cos"])
    record("annual_plus_drift", rows, ["cos", "drift"])
    record("annual_plus_sine", rows, ["cos", "sin"])
    record("annual_era_offsets", rows, ["cos", "era"])
    for era, name in enumerate(["through_aug2020", "from_sep2020"]):
        record(name, [r for r in rows if r["era"] == era], ["cos"])
    for year in sorted({r["year"] for r in rows}):
        record(f"omit_{year}", [r for r in rows if r["year"] != year], ["cos"])
    _, _, best = record("ephemeris_shape", rows, ["shape"])
    models = []
    for name, model_amp, response in [
        ("common_count", F(0), "y"),
        ("clock_ruler_product", amp, "res_fixed"),
    ]:
        coeff, _, chi = fit(rows, [], response)
        delta = chi - best
        distance = root_bounds(delta, 10**12)[0]
        models.append(
            [
                name,
                len(rows) - 1,
                *map(decimal, (model_amp, coeff[0], chi, delta, distance)),
            ]
        )
    write(output, "fits", "fit n dof amplitude_e18 se_e18 lo95_e18 hi95_e18 chi2", fits)
    write(
        output,
        "models",
        "law dof amplitude_e18 intercept_e18 chi2 delta_chi2 distance_se",
        models,
    )
    write(
        output,
        "waveform",
        "mjd phase centered_measurement_e18 error_e18 prediction_at_1au_reference_e18 fitted_cosine_e18",
        [
            [
                decimal(r["mjd"], 2),
                *map(
                    decimal,
                    (
                        r["phase"],
                        r["y"] - beta[0],
                        r["sigma"],
                        r["shift"],
                        beta[1] * r["cos"],
                    ),
                ),
            ]
            for r in rows
        ],
    )
    print("Fixed-phase annual fit and ephemeris fit (fractional units of 1e-18)")
    for row in (fits[0], fits[-1], *models):
        print(*row)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    run(parser.parse_args().output)
