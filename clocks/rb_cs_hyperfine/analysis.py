"""Finite spin and transport identities and a retrospective Rb/Cs fountain comparison."""

import argparse
import csv
from datetime import date, timedelta
from fractions import Fraction as F
from pathlib import Path

from clocks.process_rates.hajduch_measured_load import line_fit
from clocks.solar_potential.hajduch_yb_solar import MASS_AU, YEAR, cosine
from gravity.static_fields.compare_static_gravity import root_bounds
from quantum.electron_current.field_analysis import decimal, outward, write

HERE = Path(__file__).resolve().parent
SPINS = {"Rb87": F(3, 2), "Cs133": F(7, 2)}
ZERO_DATE = 55199
E15 = 10**15


def read(name):
    with (HERE / (name + ".csv")).open() as stream:
        return list(csv.DictReader(stream))


def spin_levels(spin):
    return -(spin + 1) / 2, spin / 2


def gap_slope(spin, power):
    lo, hi = spin_levels(spin)
    return (hi**power - lo**power) / (hi - lo)


def ratio_change(x, power, strength=1):
    rb, cs = (gap_slope(s, power) for s in SPINS.values())
    assert 1 + cs * strength * x > 0 and 1 + rb * strength * x > 0
    return (rb - cs) * strength * x / (1 + cs * strength * x)


def check_pair_exchange(spin, output_rows):
    """Use 4 s.t = 2 Swap - 1 on one electron and N spin-1/2 constituents."""
    count = int(2 * spin)
    basis = range(2 ** (count + 1))
    # Both m_F=0 nuclear sublevels have equal multiplicity. In this basis
    # the two spin eigenvectors have uniform magnitudes and relative sign ±1.
    lo, hi = spin_levels(spin)
    for sign, k in [(-1, lo), (1, hi)]:
        v = [
            (sign if bits & 1 else 1) if bits.bit_count() == (count + 1) // 2 else 0
            for bits in basis
        ]
        total = [0] * len(v)
        for nuclear_bit in range(1, count + 1):
            mask = 1 | (1 << nuclear_bit)
            partner = [
                bits ^ mask if (bits ^ (bits >> nuclear_bit)) & 1 else bits
                for bits in basis
            ]
            term = v
            for _ in range(3):
                term = [2 * term[j] - term[i] for i, j in enumerate(partner)]
            total = [a + b for a, b in zip(total, term)]
        level = -F(3, 32) * count + F(7, 16) * k
        assert total == [64 * level * z for z in v]
        output_rows.append([count, k, level / (hi - lo), k**3 / (hi - lo)])
    # Every common single-pair spectral function is determined by two values.
    for singlet, triplet in [(F(-3, 4), F(1, 4)), (F(5, 11), F(12, 7))]:
        a, b = (singlet + 3 * triplet) / 4, triplet - singlet
        assert a - 3 * b / 4 == singlet and a + b / 4 == triplet
        assert (count * a + b * hi - (count * a + b * lo)) / (hi - lo) == b


def check_mechanics(output):
    # Exact static spherical reference with an exterior boundary at 2 au.
    # Radii here are algebra checks; empirical templates use the dated ephemeris.
    radii = (F(99, 100), F(1), F(101, 100))
    boundary = F(2)
    f = lambda r: (1 - MASS_AU / (2 * r)) / (1 + MASS_AU / (2 * r))

    def inverse_areal(r):
        return 1 / (r * (1 + MASS_AU / (2 * r)) ** 2)

    def phi(r, datum):
        return datum + MASS_AU * (inverse_areal(r) - inverse_areal(boundary))

    def field(r, datum):
        return phi(r, datum) - phi(F(1), datum)

    for r in radii:
        assert field(r, F(0)) == field(r, F(11, 13))
    ra, rm, rb = radii
    assert phi(ra, 0) - phi(rb, 0) == MASS_AU * (
        (inverse_areal(ra) - inverse_areal(rm))
        + (inverse_areal(rm) - inverse_areal(rb))
    )
    coeffs = []
    pair_rows = []
    for species, spin in SPINS.items():
        check_pair_exchange(spin, pair_rows)
        lo, hi = spin_levels(spin)
        # In the m_F=0 block the diagonal is -1/4, and the off-diagonal
        # element is (I+1/2)/2. Apply each matrix power to both spin vectors.
        diag, off = F(-1, 4), (spin + F(1, 2)) / 2
        # Compare actual pair-cubic transport with the endpoint gap formula.
        # The cubic identity follows by interpolation on singlet and triplet.
        pair_works = []
        for k in (lo, hi):
            coefficient = -F(3, 32) * int(2 * spin) + F(7, 16) * k
            e0, e1 = (100 + k + field(r, 0) * coefficient for r in (ra, rb))
            w = f(rb) * e1 - f(ra) * e0
            assert w - (f(rb) - f(ra)) * (100 + k) == coefficient * (
                f(rb) * field(rb, 0) - f(ra) * field(ra, 0)
            )
            pair_works.append(w)
        assert pair_works[1] - pair_works[0] == (hi - lo) * (
            f(rb) * (1 + F(7, 16) * field(rb, 0))
            - f(ra) * (1 + F(7, 16) * field(ra, 0))
        )
        for n in range(4):
            for parity, k in [(-1, lo), (1, hi)]:
                v, w = 1, parity
                for _ in range(n):
                    v, w = diag * v + off * w, off * v + diag * w
                assert (v, w) == (k**n, parity * k**n)
            coeffs.append(
                [species, n, lo**n / (hi - lo), hi**n / (hi - lo), gap_slope(spin, n)]
            )

            # Work in units of A at the calibration site. The scalar 100 only
            # keeps rest energies positive in this algebra check.
            def energy(k, r):
                return 100 + k + field(r, 0) * k**n

            def work(k, a, b):
                return f(b) * energy(k, b) - f(a) * energy(k, a)

            for a, b in [(ra, rb), (rb, ra)]:
                for k in [lo, hi]:
                    assert work(k, a, b) == work(k, a, rm) + work(k, rm, b)
                    excess = work(k, a, b) - (f(b) - f(a)) * (100 + k)
                    assert excess == k**n * (f(b) * field(b, 0) - f(a) * field(a, 0))
                gap = lambda r: energy(hi, r) - energy(lo, r)
                assert work(hi, a, b) - work(lo, a, b) == f(b) * gap(b) - f(a) * gap(a)
    write(
        output,
        "pair_work",
        "nuclear_spin_halves K_eigenvalue pair_cubic_work_over_gap collective_cubic_work_over_gap",
        pair_rows,
    )
    for n in range(3):
        assert ratio_change(field(ra, 0), n) == 0
    assert gap_slope(SPINS["Rb87"], 3) - gap_slope(SPINS["Cs133"], 3) == -3
    write(
        output,
        "spin_response",
        "species power lower_work_over_gap upper_work_over_gap fractional_gap_slope",
        coeffs,
    )


def fit_fountains(output, delta_u):
    orbit = {r["days_from_perihelion"]: F(r["range_au"]) for r in read("earth_sun")}
    rows = []
    for r in read("fountain_points"):
        label = r["days_from_perihelion"]
        day = F(label)
        phase = day / YEAR
        x = MASS_AU * (1 / orbit[label] - 1)
        rows.append(
            dict(
                y=F(r["ratio_e15"]),
                sigma=F(r["sigma_e15"]),
                day=day,
                year=(date(1858, 11, 17) + timedelta(days=int(day + ZERO_DATE))).year,
                cos=cosine(phase),
                sin=cosine(phase - F(1, 4)),
                drift=phase,
                solar=F(round(x / delta_u * 10**14), 10**14),
                field=x,
            )
        )
    assert len(rows) == len(orbit) == len({r["day"] for r in rows}) == 24
    fits = []

    def fit(name, data, cols):
        beta, cov, chi = line_fit(data, cols, "y", "sigma")
        se = root_bounds(cov[1][1], 10**14)
        fits.append(
            [
                name,
                len(data),
                len(data) - len(beta),
                decimal(beta[1]),
                *outward(*se, 12),
                decimal(chi),
            ]
        )
        return beta

    b = fit("fixed_phase", rows, ["cos"])
    fit("cosine_with_drift", rows, ["cos", "drift"])
    fit("cosine_with_quadrature", rows, ["cos", "sin"])
    es = fit("dated_distance", rows, ["solar"])
    for year in sorted({r["year"] for r in rows}):
        fit("omit_" + str(year), [r for r in rows if r["year"] != year], ["cos"])
    write(output, "fits", "fit n dof amplitude_e15 se_low_e15 se_high_e15 chi2", fits)
    table = []
    for row in rows:
        x = row["field"]
        cubic = ratio_change(x, 3)
        assert abs(cubic + 3 * x) < F("4e-19")
        table.append(
            [
                decimal(row["day"], 3),
                decimal(row["cos"]),
                decimal(row["y"] - b[0]),
                decimal(b[1] * row["cos"]),
                decimal(es[1] * row["solar"]),
                decimal(cubic * E15, 6),
            ]
        )
    write(
        output,
        "waveform",
        "days_from_perihelion cos observed_minus_intercept_e15 fitted_cosine_e15 fitted_distance_e15 unit_cubic_e15",
        table,
    )


def run(output):
    output.mkdir(exist_ok=True, parents=True)
    check_mechanics(output)
    pub = {r["observable"]: r for r in read("published")}
    amp = pub["fixed_phase_semiamplitude"]
    mean, sigma = (
        F(amp[key]) * F("1e-16") for key in ("value", "standard_uncertainty")
    )
    delta_u = F(pub["potential_semiamplitude"]["value"]) * F("1e-10")
    fit_fountains(output, delta_u)
    z = F("1.96")
    lo, hi = mean - z * sigma, mean + z * sigma
    # Two equal and opposite field offsets. Exact midpoint-normalized
    # half-difference of the model, compared to the first-order annual template.
    unit = (ratio_change(delta_u, 3) - ratio_change(-delta_u, 3)) / 2
    assert abs(unit + 3 * delta_u) < F("1e-27")
    slope = pub["solar_response"]
    k, sk = (F(slope[key]) * F("1e-6") for key in ("value", "standard_uncertainty"))
    limits = [
        ("observed_amplitude_nominal95", lo, hi),
        ("published_differential_slope_nominal95", k - z * sk, k + z * sk),
        (
            "cubic_lambda_nominal95_from_published_slope",
            -(k + z * sk) / 3,
            -(k - z * sk) / 3,
        ),
        ("common_rate_amplitude", F(0), F(0)),
        ("unit_quadratic_amplitude", F(0), F(0)),
        ("unit_cubic_symmetric_semiamplitude", unit, unit),
        (
            "unit_cubic_magnitude_over_larger_95_endpoint",
            abs(unit) / max(abs(lo), abs(hi)),
            abs(unit) / max(abs(lo), abs(hi)),
        ),
    ]
    write(
        output,
        "constraints",
        "quantity low high",
        [[n, *outward(a, b, 28)] for n, a, b in limits],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=HERE)
    run(parser.parse_args().output)
