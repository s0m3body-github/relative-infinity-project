"""Score a fixed quadrupolar stress and its reciprocal readout on the binary clocks."""

import argparse
import json
from cmath import exp, phase
from functools import cache
from math import acos, fsum, pi, sqrt
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report
from .. import study as old
from . import response

HERE = Path(__file__).parent
REF = "Prompt GR quadrupole with identical masses, spin and early eclipse clock"


@cache
def kernels():
    return json.loads((HERE / "data/kernels.json").read_text())


def dynamical(mass, radius):
    mat = old.material
    return sqrt((mat.SOLAR_RADIUS * radius) ** 3 / (mat.SOLAR_TIME * mass))


def load(name):
    if name == "compact":
        return 0.2, (2 * pi / sqrt(0.8),), (1.0,), 2 * pi / sqrt(0.8)
    data = kernels()[name]
    return (
        data["static"]["inertia"],
        data["periods"],
        data["weights"],
        data["rms_dimensionless"],
    )


def shares(m1, m2):
    beta = float(old.impedance.delayed_share(m1, m2))
    return beta * m2 / (m1 + m2), beta * m1 / (m1 + m2)


def reading(period, m1, m2, r1, r2, spin, models):
    a, b = shares(m1, m2)
    angular = 4 * pi / period
    stars, signals, rms, slow = [], [], [], []
    for mass, radius, name in zip((m1, m2), (r1, r2), models, strict=True):
        inertia, periods, weights, rms_dimensionless = load(name)
        stars.append(old.Response(inertia, 1))
        scale = dynamical(mass, radius)
        times = [p * scale for p in periods]
        signals.append(response.port(angular, times, weights))
        rms.append(rms_dimensionless * scale)
        slow.append(fsum(w for w, t in zip(weights, times, strict=True) if t >= 500))
    prompt = old.impedance.circular(period, m1, m2, r1, r2, spin, stars=stars)
    h = 1 - a - b + a * signals[0] + b * signals[1]
    # An enclosure for every stable reciprocal spectrum with these two static compliances.
    floor = (
        max(
            0,
            1
            - a * (1 - response.real_floor(angular, rms[0]))
            - b * (1 - response.real_floor(angular, rms[1])),
        )
        ** 2
    )
    rate = prompt["directional"]
    return dict(
        candidate=rate * abs(h) ** 2,
        reference=prompt["reference"],
        masses=[m1, m2],
        radii=[r1, r2],
        spin=spin,
        period_s=period,
        models=models,
        rms_s=rms,
        weight_at_least_500_s=slow,
        power=abs(h) ** 2,
        phase_rad=phase(h),
        static_candidate_outer=[rate, rate * floor],
        feedback=prompt["energy_balance"]["spin_feedback"],
    )


def outer(period, masses, radii, spin_max, models):
    """Cover every point in a mass/radius box and every distribution with these static constants."""
    a, b = masses
    beta = old.impedance.share_range(a, b)[1]
    fractions = (b[1] / (a[0] + b[1]), a[1] / (a[1] + b[0]))
    stars = []
    real = 1.0
    for mass, radius, f, name in zip(masses, radii, fractions, models, strict=True):
        inertia, _, _, rms = load(name)
        stars.append(old.Response(inertia, 1))
        largest = rms * dynamical(mass[0], radius[1])
        real -= beta * f * (1 - response.real_floor(4 * pi / period, largest))
    prompt = old.impedance.bounds(period, masses, radii, spin_max, stars=stars)[
        "reference"
    ]
    native = old.prior.binary.relative_power()
    return dict(
        candidate=(native * prompt[0], native * prompt[1] * max(0, real - 1e-12) ** 2),
        reference=prompt,
    )


PULSAR = ("corsico", "compact")
ECLIPSE = ("577", "secondary")


def radio(m, q, r, models=PULSAR):
    return reading(old.pulsar_period(), m, m * q, r, old.prior.NS_RADIUS, 0, models)


@cache
def j0348():
    _, measured, band = old.prior.binary.chime_band()
    m0, m1 = old.J0348_MASS
    q0, q1 = old.J0348_RATIO
    boxes = []
    for m in old.subdivisions((m0, m1), 12):
        for q in old.subdivisions((q0, q1), 12):
            boxes.append(
                outer(
                    old.pulsar_period(),
                    (m, (m[0] * q[0], m[1] * q[1])),
                    (old.J0348_RADIUS, old.prior.NS_RANGE),
                    0,
                    PULSAR,
                )
            )
    limits = {
        key: (min(x[key][0] for x in boxes), max(x[key][1] for x in boxes))
        for key in ("candidate", "reference")
    }
    result = old.prior.range_score(
        "j0348-overlap-radiation",
        old.prior.binary.CHIME,
        "Reach the corrected radio interval on the original two-error optical calibration with the reciprocal quadrupole and independently reconstructed stellar shape.",
        Reading("Corrected combined timing", float(measured), 7),
        list(map(float, band)),
        radio(0.172, 11.70, 0.065),
        limits,
        [],
        1e15,
        "fs/s orbital period derivative",
    )
    fits = old.prior.spectra.fits()
    alternative = fits["witness"]
    mass, q, gravity = (alternative[k] for k in ("mass", "q", "log_g"))
    result["alternative_spectrum"] = radio(
        mass, q, old.material.gravity_radius(mass, gravity) / old.material.SOLAR_RADIUS
    )
    result["edge_example"] = radio(m0, q0, old.J0348_RADIUS[1])
    star = kernels()["corsico"]["static"]
    result["direct_profile"] = radio(star["mass_solar"], q0, star["radius_solar"])
    # Invert the real-part bound on the entire original optical domain.
    # Magnitude of prompt decay increases with both m and q. a(q) increases for q>1.
    angular = 4 * pi / old.pulsar_period()
    max_a = shares(1, q1)[0]
    max_ns_time = load("compact")[3] * dynamical(m0 * q0, old.prior.NS_RANGE[1])
    prompt_min = (
        abs(result["edge_example"]["reference"])
        * 1e15
        * old.prior.binary.relative_power()
    )
    loss = 1 - sqrt(abs(float(band[0])) / prompt_min)
    required = (
        acos(1 - (loss - (1 - response.real_floor(angular, max_ns_time))) / max_a)
        / angular
    )
    scale = dynamical(m0, old.J0348_RADIUS[1])
    result["required_compliance"] = dict(
        minimum_rms_s=required,
        maximum_available_rms_s=load("corsico")[3] * scale,
        minimum_apsidal_over_inertia=1.5 * (required / (2 * pi * scale)) ** 2,
        calibrated_apsidal_over_inertia=star["apsidal"] / star["inertia"],
    )
    # These are threshold diagnostics using the radio band, never input to either forecast.
    result["mass_at_fast_edge_solar"] = [
        dict(
            q=q,
            radius_solar=radius,
            **{
                law: old.crossing(
                    lambda mass: radio(mass, q, radius)[law] * 1e15 - float(band[0]),
                    0.13,
                    0.185,
                )
                for law in ("candidate", "reference")
            },
        )
        for q, radius in ((q0, old.J0348_RADIUS[1]), (11.70, 0.065))
    ]
    for row in result["mass_at_fast_edge_solar"]:
        row["inclination_at_edge_deg"] = {
            law: old.prior.binary.independent_mass_controls(row[law], row["q"])[
                "inclination_deg"
            ]
            for law in ("candidate", "reference")
        }
    result["independent_shapes_at_edge"] = {
        name: radio(m0, q0, old.J0348_RADIUS[1], (name, "compact"))
        for name in ("581", "582")
    }
    return result


@cache
def j0651():
    p, band, measured = old.eclipse_inputs()
    ec = old.prior.records.eclipses
    base = reading(p, 0.247, 0.49, ec.R1, ec.R2, 0, ECLIPSE)
    linked = old.prior.optical_orbit(p, 0.262, 1)
    witness = reading(p, *linked["masses"], *linked["radii"], 1, ECLIPSE)
    limits = outer(
        p,
        ((0.232, 0.262), (0.47, 0.51)),
        ((0.0359, 0.0383), (0.0132, 0.0152)),
        1,
        ECLIPSE,
    )
    result = old.prior.range_score(
        "j0651-overlap-radiation",
        old.survey_record.SOURCE,
        "Reach the survey timing band with an attainable one-error Brown calibration, thermal primary and fixed quadrupole stress.",
        measured,
        band,
        base,
        limits,
        [witness],
        1e12,
        "10^-12 s/s orbital period derivative",
    )
    result["linked_velocity_km_s"] = 616.9
    result["linked_inclination_deg"] = 84.4
    result["carbon_secondary_control"] = carbon(witness)
    alternate = old.prior.optical_orbit(p, 0.262, 1, 620.0, 84.4)
    check = reading(p, *alternate["masses"], *alternate["radii"], 1, ECLIPSE)
    endpoints = carbon(check)
    # Increasing inertia reduces every known weight by a common factor. The disc
    # at .18 therefore contains all discs at intermediate inertia; spin response
    # increases in magnitude. Combine its extrema with both prompt endpoints.
    high = endpoints[-1]
    result["carbon_velocity_example"] = dict(
        velocity_km_s=620.0,
        inclination_deg=84.4,
        masses=check["masses"],
        radii=check["radii"],
        spin=1,
        endpoints=endpoints,
        all_inertias_and_phases=[
            high["candidate_outer"][0],
            high["candidate_outer"][1] * endpoints[0]["reference"] / high["reference"],
        ],
    )
    return result


def carbon(witness):
    """Fuller & Lai Table 1, unit mass-normalized modes, plus any unresolved passive returns."""
    frequencies = (2.08, 0.298, 0.186, 0.125, 0.0900, 0.0821, 0.0715)
    qnorm = (0.428, 0.00127, 0.00260, 0.0000325, 0.0000891, 0.000424, 0.0000691)
    p = witness["period_s"]
    m, n = witness["masses"]
    r, s = witness["radii"]
    a, b = shares(m, n)
    omega = 4 * pi / p
    first = load("577")
    first_signal = response.port(omega * dynamical(m, r), first[1], first[2])
    result = []
    for inertia in (0.16, 0.18):
        w = [q * q * 4 * pi / (15 * inertia) for q in qnorm]
        known = sum(
            weight * exp(-1j * omega * 2 * pi * dynamical(n, s) / f)
            for weight, f in zip(w, frequencies, strict=True)
        )
        h = 1 - a - b + a * first_signal + b * known
        radius = b * (1 - sum(w))
        prompt = old.impedance.circular(
            p,
            m,
            n,
            r,
            s,
            witness["spin"],
            stars=(old.Response(first[0], 1), old.Response(inertia, 1)),
        )
        rate = prompt["directional"] * 1e12
        result.append(
            dict(
                inertia=inertia,
                unresolved_secondary_weight=1 - sum(w),
                reference=prompt["reference"] * 1e12,
                candidate_outer=[
                    rate * min(1, abs(h) + radius) ** 2,
                    rate * max(0, abs(h) - radius) ** 2,
                ],
            )
        )
    return result


@cache
def arrivals():
    ec = old.prior.records.eclipses
    _, _, p, journal, _ = ec.reduction("journal")
    late, cal = ec.extended_calibration(p)
    trial = reading(p, 0.26, 0.50, 0.0371, 0.0142, 0, ECLIPSE)
    original = old.material.j0651_report()

    def score(law):
        point = ec.evaluate(cal, trial[law], 0)
        return Score(
            point["predictions_s"],
            point["joint_square"] <= point["threshold"],
            dict(witness_square=point["joint_square"], threshold=point["threshold"]),
        )

    result = paired_report(
        "j0651-overlap-arrivals",
        old.material.J0651,
        original["criterion"],
        REF,
        original["comparison"]["unit"],
        [
            Reading(
                f"{r.facility}, day {r.epoch*p/old.prior.binary.DAY:.2f}", v, r.error
            )
            for r, v in zip(late, cal["observed"], strict=True)
        ],
        score("candidate"),
        score("reference"),
        family="General relativity",
    )
    result["nominal"] = trial
    result["older_law"] = original["metrics"]
    result["old_eight_residuals_s"] = [
        p["hajduch_minus_observed"] for p in original["comparison"]["points"]
    ]
    result["old_central_rate"] = original["nominal_rate"]
    # Hold the newer central timing inputs fixed while restoring the two previous
    # port assumptions in turn. This attributes the original eight-arrival failure.
    original_share = 1 - original["nominal_contacts"][0][1]
    times = (
        old.material.kelvin_time(0.26, 0.0371 * old.material.SOLAR_RADIUS),
        old.material.kelvin_time(0.50, 0.0142 * old.material.SOLAR_RADIUS),
    )

    def ablate(share, thermal):
        a, b = shares(0.26, 0.50)
        if thermal:
            parts = [
                response.port(
                    4 * pi / p * dynamical(m, r), load(name)[1], load(name)[2]
                )
                for m, r, name in zip(
                    (0.26, 0.50), (0.0371, 0.0142), ECLIPSE, strict=True
                )
            ]
        else:
            parts = [exp(-4j * pi * t / p) for t in times]
        h = 1 - share + share * (a * parts[0] + b * parts[1]) / (a + b)
        rate = trial["reference"] * old.prior.binary.relative_power() * abs(h) ** 2
        return dict(rate=rate, chi_square=ec.evaluate(cal, rate, 0)["joint_square"])

    result["ablations"] = {
        name: ablate(beta, thermal)
        for name, beta, thermal in (
            ("old_storage_and_periods", original_share, False),
            ("reciprocal_junction_only", sum(shares(0.26, 0.50)), False),
            ("thermal_periods_only", original_share, True),
            ("both", sum(shares(0.26, 0.50)), True),
        )
    }
    result["journal"] = dict(
        candidate=ec.evaluate(journal, trial["candidate"], 0)["joint_square"],
        reference=ec.evaluate(journal, trial["reference"], 0)["joint_square"],
        best_any_constant_rate=old.material.best_timing(
            journal, -float("inf"), float("inf")
        )["joint_square"],
        threshold=ec.THRESHOLD[11],
    )
    return result


def j1738():
    old_report = old.prior.radiation.pulsar_report()
    days = float(old.prior.radiation.DAYS)
    nominal = reading(
        days * old.prior.binary.DAY,
        0.181,
        0.181 * 8.1,
        0.037,
        old.prior.NS_RADIUS,
        0,
        ("581", "compact"),
    )
    return dict(
        nominal=nominal,
        readings=[
            dict(
                measured=r["observed"],
                sd=r["observed_se"],
                scalar=r["hajduch"],
                candidate_residual=nominal["candidate"] * 1e15 - r["observed"],
                reference_residual=nominal["reference"] * 1e15 - r["observed"],
            )
            for r in old_report["comparison"]["points"]
        ],
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    opt = parser.parse_args()
    opt.out.mkdir(exist_ok=True, parents=True)
    output = dict(cases=[j0348(), j0651(), arrivals()], j1738_control=j1738())
    (opt.out / "orbits.json").write_text(
        json.dumps(output, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
