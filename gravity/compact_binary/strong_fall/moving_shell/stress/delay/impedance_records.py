"""Published binary clocks for the reciprocal stellar-load hypothesis."""

from functools import cache
from itertools import product
from math import log10, pi, radians, sin, sqrt
from pathlib import Path

from simulator.comparison import Reading, paired_report, rows
from .. import records as binary
from ..spectra import records as spectra
from ...kick import radiation
from . import hot_star, impedance, material, records, response, survey_record
from .structure.stellar import LEGACY_PAIR

HERE = Path(__file__).parent
SUN_METRES = material.SOLAR_RADIUS * hot_star.C
NS_RADIUS = 12000 / SUN_METRES
NS_RANGE = (0, 30000 / SUN_METRES)
BROWN = "https://arxiv.org/abs/1604.04269"
MATA = "https://arxiv.org/abs/2004.02901"


def range_score(
    case,
    source,
    criterion,
    reading,
    observed_band,
    nominal,
    enclosure,
    witnesses,
    scale,
    unit,
):
    def score(key):
        prediction = nominal[key] * scale
        limits = [v * scale for v in enclosure[key]]
        result = binary.band_score(prediction, limits, observed_band)
        reached = any(
            observed_band[0] <= row[key] * scale <= observed_band[1]
            for row in (nominal, *witnesses)
        )
        if result.passed != reached:
            raise ArithmeticError(
                f"Unresolved enclosure or invalid witness for {case} {key}"
            )
        return result

    report = paired_report(
        case,
        source,
        criterion,
        "Prompt GR quadrupole with identical orbit, stellar calibration and external corrections",
        unit,
        [reading],
        score("candidate"),
        score("reference"),
        family="General relativity",
    )
    report.update(nominal=nominal, witnesses=witnesses, enclosure=enclosure)
    return report


def brown_bounds(period, errors, pieces=5, primary_cap=None, *, stars=LEGACY_PAIR):
    intervals = [
        (v - errors * sd, v + errors * sd)
        for v, sd in ((0.247, 0.015), (0.49, 0.02), (0.0371, 0.0012), (0.0142, 0.0010))
    ]
    if primary_cap is not None:
        lo, hi = intervals[0]
        if primary_cap < lo:
            raise ValueError("Mass cap excludes the whole calibration range")
        intervals[0] = (lo, min(hi, primary_cap))
    grids = []
    for lo, hi in intervals:
        grid = [lo + (hi - lo) * i / pieces for i in range(pieces + 1)]
        grids.append(tuple(zip(grid, grid[1:])))
    combined = {}
    for m, n, r, s in product(*grids):
        cell = impedance.bounds(period, (m, n), (r, s), spin_max=1, stars=stars)
        for key, (lo, hi) in cell.items():
            a, b = combined.get(key, (lo, hi))
            combined[key] = (min(a, lo), max(b, hi))
    return combined


def optical_orbit(
    period, primary, spin, velocity=616.9, inclination=84.4, *, stars=LEGACY_PAIR
):
    """Keep the measured primary velocity and the two eclipse radius ratios fixed."""
    ec = records.eclipses
    ratio = (
        1000
        * velocity
        / (
            hot_star.C
            * sin(radians(inclination))
            * (2 * pi * ec.T_SUN / period) ** (1 / 3)
        )
    )
    lo, hi = 0.0, 1.0
    while hi / (primary + hi) ** (2 / 3) < ratio:
        hi *= 2
    for _ in range(55):
        mass = (lo + hi) / 2
        if mass / (primary + mass) ** (2 / 3) < ratio:
            lo = mass
        else:
            hi = mass
    companion = (lo + hi) / 2
    scale = ((primary + companion) / (ec.M1 + ec.M2)) ** (1 / 3)
    return impedance.circular(
        period, primary, companion, ec.R1 * scale, ec.R2 * scale, spin, stars=stars
    )


@cache
def eclipse():
    ec = records.eclipses
    _, _, period, journal, _ = ec.reduction("journal")
    _, late = ec.extended_calibration(period)
    fit, observed, _ = survey_record.timing_measurement()
    reading = Reading(
        "ZTF and four early eclipse groups", fit["scan"][0][0], fit["uncertainty"]["sd"]
    )

    def predict(m, n, spin):
        return impedance.circular(period, m, n, ec.R1, ec.R2, spin)

    nominal = predict(0.247, 0.49, 0)
    resting = predict(0.277, 0.520, 0)
    synchronous = predict(0.277, 0.520, 1)
    witnesses = [resting, synchronous, predict(0.277, 0.530, 0)]
    result = range_score(
        "j0651-load-radiation",
        survey_record.SOURCE,
        "Reach the widened survey interval with an attainable stellar calibration inside two Brown mass errors, two radius errors and zero to synchronous feedback.",
        reading,
        observed,
        nominal,
        brown_bounds(period, 2),
        witnesses,
        1e12,
        "10^-12 s/s orbital period derivative",
    )
    feedback = 1 - resting["candidate"] / synchronous["candidate"]
    free_decay = material.best_timing(journal, -float("inf"), float("inf"))
    cap = 0.255
    vel_cut = [
        v * cap / optical_orbit(period, cap, 0, v, i)["masses"][1]
        for v, i in product((606.9, 626.9), (79.8, 89.0))
    ]
    linked_cap = optical_orbit(period, cap, 1)
    result.update(
        one_error_outer=brown_bounds(period, 1),
        one_error_reference_example=predict(0.262, 0.510, 1),
        primary_mass_cut=dict(
            mass=cap,
            outer=brown_bounds(period, 2, 8, cap),
            linked_example=linked_cap,
            K2_central_km_s=616.9 * cap / linked_cap["masses"][1],
            K2_cut_range_km_s=[min(vel_cut), max(vel_cut)],
        ),
        linked_optical_inputs=[
            optical_orbit(period, m, s)
            for m, s in product((0.247, 0.262, 0.277), (0, 1))
        ],
        old_mass_comparison=predict(ec.M1, ec.M2, 0),
        minimum_feedback_at_example=(1 - resting["candidate"] * 1e12 / observed[1])
        / feedback,
        witness_primary_velocity_km_s=(2 * pi * ec.T_SUN / period) ** (1 / 3)
        * 0.520
        / (0.277 + 0.520) ** (2 / 3)
        * hot_star.C
        / 1000
        * sin(radians(84.4)),
        witness_log_g=log10(
            100 * hot_star.C * ec.T_SUN * 0.277 / (ec.R1 * ec.R_SUN_SECONDS) ** 2
        ),
        eclipse_squares={
            name: {
                key: [
                    ec.evaluate(cal, row[key], 0)["joint_square"]
                    for cal in (late, journal)
                ]
                for key in ("candidate", "reference")
            }
            for name, row in (
                ("central", nominal),
                ("synchronous_example", synchronous),
            )
        },
        eclipse_thresholds=[ec.THRESHOLD[8], ec.THRESHOLD[11]],
        journal_any_constant_rate=dict(
            pdot=free_decay["pdot"], minimum_square=free_decay["joint_square"]
        ),
        free_survey_clock=fit["survey_only"]["local_best"][0],
        sources=[survey_record.SOURCE, BROWN, material.J0651],
    )
    return result


def pulsar_box(period, m, q, radius, *, stars=LEGACY_PAIR):
    companion = (m[0] * q[0], m[1] * q[1])
    return impedance.bounds(period, (m, companion), (radius, NS_RANGE), stars=stars)


@cache
def j0348():
    period = float(binary.PDAYS) * binary.DAY
    _, obs, band = binary.chime_band()

    def predict(m, q, r):
        return impedance.circular(period, m, m * q, r, NS_RADIUS)

    nominal = predict(0.172, 11.70, 0.065)
    example = predict(0.168, 11.50, 0.071)
    outer = pulsar_box(period, (0.166, 0.178), (11.44, 11.96), (0.055, 0.075))
    result = range_score(
        "j0348-load-radiation",
        binary.CHIME,
        "Reach the corrected radio interval on the original two-error optical mass, mass-ratio and radius calibration.",
        Reading("Corrected combined timing", float(obs), 7),
        list(map(float, band)),
        nominal,
        outer,
        [example],
        1e15,
        "fs/s orbital period derivative",
    )
    star = spectra.fits()["primary"]
    radius = (
        material.gravity_radius(star["mass"], star["physical_log_g"])
        / material.SOLAR_RADIUS
    )
    result.update(
        spectral_alternative=predict(
            star["mass"], binary.optical.velocities()["ratio"], radius
        ),
        sources=[binary.CHIME, binary.VLT, spectra.TRACK],
    )
    return result


@cache
def j1012(calibration, *, stars=LEGACY_PAIR, case_prefix="j1012-load-"):
    vlbi, timing, epta = rows(HERE / "j1012-orbits.csv")
    row = {"vlbi": vlbi, "epta": epta}[calibration]
    obs = float(row["intrinsic"])
    minus, plus = float(row["intrinsic_minus"]), float(row["intrinsic_plus"])
    period = 0.6046727138556 * binary.DAY
    nominal = impedance.circular(
        period, 0.165, 0.165 * 10.44, 0.047, NS_RADIUS, stars=stars
    )
    outer = pulsar_box(
        period, (0.135, 0.195), (10.22, 10.66), (0.043, 0.053), stars=stars
    )
    result = range_score(
        case_prefix + calibration,
        row["source"],
        "Use the reported intrinsic derivative and twice its asymmetric errors, with two marginal optical errors and negligible mass loss and tides.",
        Reading(
            row["campaign"] + " with " + row["astrometry"] + " astrometry",
            obs,
            (minus if minus == plus else None),
        ),
        (obs - 2 * minus, obs + 2 * plus),
        nominal,
        outer,
        [],
        1e15,
        "fs/s orbital period derivative",
    )
    result.update(
        asymmetric_errors_fs=[minus, plus],
        optical_source=MATA,
        component_rows=[vlbi, timing, epta],
        epta_apparent_with_vlbi_fs=float(epta["apparent"])
        - float(vlbi["shklovskii"])
        - float(vlbi["galactic"]),
        epta_shared_vlbi_sd_upper_fs=float(epta["apparent_sd"])
        + float(vlbi["shklovskii_plus"])
        + float(vlbi["galactic_plus"]),
        sources=[row["source"], MATA],
    )
    return result


def additional_clocks():
    """Check the previous seven-system calibration, including its noncentral inputs."""
    ps = float(radiation.DAYS) * binary.DAY
    pulsar = impedance.circular(ps, 0.181, 8.1 * 0.181, 0.037, NS_RADIUS)
    old_radio = radiation.pulsar_report()
    radio_readings = [
        dict(
            observed=row["observed"],
            sd=row["observed_se"],
            candidate_minus_observed=pulsar["candidate"] * 1e15 - row["observed"],
            reference_minus_observed=pulsar["reference"] * 1e15 - row["observed"],
        )
        for row in old_radio["comparison"]["points"]
    ]
    q, r, s = 0.395, 0.139, 0.280
    h = impedance.transfer(
        1, 1, q, sqrt(5 * (1 + q) * r**3 / 4), sqrt(5 * (1 + 1 / q) * s**3 / 4)
    )

    def hot(power):
        p, loss = float(hot_star.P), float(hot_star.LOSS)
        speed = (loss * (1 + q) ** 2 / q * 5 / (192 * pi * power)) ** 0.2
        k2 = speed * hot_star.C / 1000 * sin(radians(84.146)) / (1 + q)
        return dict(
            log_g=log10(hot_star.gravity_from_decay(p, q, r, -loss, power)),
            K1=q * k2,
            K2=k2,
        )

    hot_result = dict(
        candidate=hot(abs(h) ** 2),
        reference=hot(1),
        measured_log_g=[7.75, 0.06],
        measured_K1=[292, -283, 254],
        measured_K2=[961, -139, 178],
        calibration="Published central fractional radii and mass ratio, zero tidal contribution",
    )

    def narrow_band(period, ecc, rate, correction, observed, sd):
        # All positive contacts lie within one mode cycle for R <= 30 km, M >= 1 Sun.
        weights, tail = response.weights(str(ecc))
        lag = material.kelvin_time(1.0, 30000 / hot_star.C)
        loss_bound = tail + (len(weights) * pi * lag / period) ** 2
        reference = rate + correction
        band = [reference, rate * (1 - loss_bound) + correction]
        return dict(
            reference=reference,
            candidate_outer=band,
            observed=observed,
            sd=sd,
            reference_minus_observed=reference - observed,
            candidate_minus_observed=[v - observed for v in band],
            power_loss_upper=loss_bound,
        )

    eccentric = {}
    for name in ("b1913", "j1757"):
        (days, _), (ecc, _), _, _ = records.orbit(name)
        rate = records.radiation_inputs(name)["central"]
        if name == "b1913":
            eccentric[name] = narrow_band(days * binary.DAY, ecc, rate, 0, -2398, 4)
            eccentric["b1913_vlbi_band"] = [-2421, -2397]
        else:
            nominal = records.sightline()["markers"]["NE2025"]["external_fs"]
            example = records.kinematic(
                records.table("galaxy.csv")[300], 0, (-4.46, -2.8)
            )
            eccentric[name] = narrow_band(
                days * binary.DAY, ecc, rate, nominal, -5282, 2
            )
            eccentric["j1757_at_15_kpc"] = narrow_band(
                days * binary.DAY, ecc, rate, example, -5282, 2
            )
    a, b, p, e, tilt = binary.AXES
    for name, axis in (("j0737", b), ("j0737_previous_axis_example", "1.51481")):
        rate = -radiation.midpoint(binary.projected_decay(a, axis, p, e, tilt))
        eccentric[name] = narrow_band(
            float(p) * binary.DAY, e, rate, 0, -1.247782, 0.000079
        )
        eccentric[name]["independent_gr"] = binary.double_reference(a, axis, p, e, tilt)
    return dict(
        j1738=dict(
            orbit=pulsar,
            readings=radio_readings,
            common_band=[
                old_radio["metrics"]["timing_common_low"],
                old_radio["metrics"]["timing_common_high"],
            ],
        ),
        j1539=hot_result,
        eccentric=eccentric,
    )


def main():
    import argparse
    import json

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    cases = [eclipse(), j0348(), j1012("vlbi"), j1012("epta")]
    output = dict(cases=cases, other_clocks=additional_clocks())
    (args.out / "impedance.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
