"""Use one interior for stellar spin and delay on measured binary orbits."""

import argparse
import json
from dataclasses import asdict
from functools import cache
from itertools import product
from math import atan, fsum, pi, sin, sqrt
from pathlib import Path

from simulator.comparison import Reading
from gravity.compact_binary.j0651.secondary import orbit
from .. import impedance, impedance_records as prior, material, response, survey_record
from .stellar import LEGACY, Response, polytrope

HERE = Path(__file__).parent
TABLE_FREQUENCY2 = 2.119  # Mardling & Aarseth (2001), table 1, n=1.5, l=2
J0348_MASS = (0.166, 0.178)
J0348_RATIO = (11.44, 11.96)
J0348_RADIUS = (0.055, 0.075)
FS = 1e15


def models():
    star = polytrope(1.5)
    return dict(
        mixed=LEGACY,
        uniform=polytrope(0).response,
        affine=star.response,
        tabulated=Response(star.inertia, TABLE_FREQUENCY2),
    )


def eclipse_inputs():
    _, _, period, _, _ = prior.records.eclipses.reduction("journal")
    fit, band, _ = survey_record.timing_measurement()
    return (
        period,
        band,
        Reading(
            "Four early eclipses and ZTF", fit["scan"][0][0], fit["uncertainty"]["sd"]
        ),
    )


def linked_eclipse(period, star, mass, k1=616.9, inclination=84.4):
    result = prior.optical_orbit(period, mass, 1, k1, inclination, stars=(star, star))
    return dict(result, k1_km_s=k1, inclination_deg=inclination)


def optical_witnesses(star):
    """Reprice actual joint optical fits without refitting their velocities or surfaces."""
    root = Path(orbit.__file__).parent
    archive = json.loads((root / "scale/results/joint-pressure.json").read_text())
    _, band, _ = eclipse_inputs()
    result = []
    for row in archive:
        if row["source"] not in ("sloan", "hermes_keck") or row["shape"] not in (
            "roche",
            "free_modulation",
        ):
            continue
        trials = [(0, row["optical"]["k2"], row["optical"]["theta"])]
        trials.extend((cost, k2, theta) for k2, cost, _, _, _, theta in row["profile"])
        trials.extend((x["cost"], x["k2"], x["theta"]) for x in row["clock"].values())
        feasible = {}
        for cost, k2, theta in sorted(trials, key=lambda x: x[0]):
            r1, r2, inc = theta[:3]

            def at(spin):
                return orbit.optical_decay(
                    theta[9], k2, inc, r1, r2, spin, stars=(star, star)
                )

            off, on = at(0), at(1)
            for law in ("candidate", "reference"):
                low, high = max(on[law] * 1e12, band[0]), min(off[law] * 1e12, band[1])
                if law in feasible or low > high:
                    continue
                target = (low + high) / 2
                spin = (1 - off[law] * 1e12 / target) / (1 - off[law] / on[law])
                feasible[law] = dict(
                    cost_upper=max(0.0, cost),
                    archived_delta_chi2=cost,
                    k2=k2,
                    theta=theta,
                    spin=spin,
                    rate=at(spin)[law] * 1e12,
                )
        if len(feasible) != 2:
            raise ArithmeticError("Missing feasible joint optical example")
        result.append(dict(shape=row["shape"], source=row["source"], examples=feasible))
    return result


@cache
def j0651():
    period, band, reading = eclipse_inputs()
    ec = prior.records.eclipses
    star = polytrope(1.5).response
    stars = star, star
    nominal = impedance.circular(period, 0.247, 0.49, ec.R1, ec.R2, stars=stars)
    witness = linked_eclipse(period, star, 0.262)
    result = prior.range_score(
        "j0651-structured-radiation",
        survey_record.SOURCE,
        "Reach the widened eclipse interval with an attainable calibration in one Brown mass and radius error and zero to synchronous spin work.",
        reading,
        band,
        nominal,
        prior.brown_bounds(period, 1, stars=stars),
        [witness],
        1e12,
        "10^-12 s/s orbital period derivative",
    )
    capped = linked_eclipse(period, star, 0.255, 626.9, 79.8)
    result.update(
        two_error_outer=prior.brown_bounds(period, 2, stars=stars),
        two_error_primary_cap=dict(
            mass=0.255,
            witness=capped,
            outer=prior.brown_bounds(period, 2, primary_cap=0.255, stars=stars),
        ),
        brown_source=prior.BROWN,
        eclipse_source=material.J0651,
    )
    return result


def pulsar_period():
    return float(prior.binary.PDAYS) * prior.binary.DAY


def pulsar_rate(star, m, q, radius, ns_radius=prior.NS_RADIUS):
    return impedance.circular(
        pulsar_period(), m, m * q, radius, ns_radius, stars=(star, LEGACY)
    )


def subdivisions(interval, pieces):
    lo, hi = interval
    edges = [lo + (hi - lo) * i / pieces for i in range(pieces)] + [hi]
    return zip(edges[:-1], edges[1:], strict=True)


@cache
def pulsar_bounds(star, pieces=32):
    limits = []
    for m, q in product(
        subdivisions(J0348_MASS, pieces), subdivisions(J0348_RATIO, pieces)
    ):
        companion = (m[0] * q[0], m[1] * q[1])
        limits.append(
            impedance.bounds(
                pulsar_period(),
                (m, companion),
                (J0348_RADIUS, prior.NS_RANGE),
                stars=(star, LEGACY),
            )
        )
    return {
        key: (min(x[key][0] for x in limits), max(x[key][1] for x in limits))
        for key in ("candidate", "reference")
    }


@cache
def j0348():
    _, observed, band = prior.binary.chime_band()
    star = polytrope(1.5).response
    nominal = pulsar_rate(star, 0.172, 11.70, 0.065)
    result = prior.range_score(
        "j0348-structured-radiation",
        prior.binary.CHIME,
        "Reach the corrected radio interval on the original two-error optical mass, ratio and radius with both stellar responses fixed.",
        Reading("Corrected combined timing", float(observed), 7),
        list(map(float, band)),
        nominal,
        pulsar_bounds(star),
        [],
        FS,
        "fs/s orbital period derivative",
    )
    # Apply the alternative optical parameters jointly, including the radius implied by gravity.
    fits = prior.spectra.fits()
    trial = fits["witness"]
    result["alternative_spectrum"] = [
        pulsar_rate(star, m, q, material.gravity_radius(m, g) / material.SOLAR_RADIUS)
        for m, q, g in (
            (
                fits["primary"]["mass"],
                prior.binary.optical.velocities()["ratio"],
                fits["primary"]["physical_log_g"],
            ),
            (trial["mass"], trial["q"], trial["log_g"]),
        )
    ]
    result["optical_sources"] = [prior.binary.VLT, prior.spectra.TRACK]
    return result


def crossing(function, lo, hi):
    value = function(lo)
    if value * function(hi) >= 0:
        raise ValueError("The endpoints must bracket the requested crossing")
    for _ in range(50):
        mid = (lo + hi) / 2
        if value * function(mid) > 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def passive_clock_bound(frequency2):
    """Sharp slowest J0348 decay over all positive taps within one WD return period."""
    m0, m1 = J0348_MASS
    q0, q1 = J0348_RATIO
    r0, r1 = J0348_RADIUS
    star = Response(0.2, frequency2)  # spin feedback is zero throughout this experiment
    angular = 4 * pi / pulsar_period()

    def wd_angle(mass, radius):
        return (
            angular
            * star.time_scale()
            * material.kelvin_time(mass, radius * material.SOLAR_RADIUS)
        )

    phi_lo, phi_hi = wd_angle(m1, r0), wd_angle(m0, r1)
    ns_hi = angular * material.kelvin_time(
        m0 * q0, prior.NS_RANGE[1] * material.SOLAR_RADIUS
    )
    a = q0 * (q0 - 1) ** 2 / (4 * (1 + q0) ** 3)
    anchor_lo = atan(a * sin(phi_lo))
    if not (0 < phi_lo <= phi_hi < pi / 2 and ns_hi < 2 * anchor_lo):
        raise ValueError(
            "The projection proof needs a short compact-star return and a first-quadrant white-dwarf phase"
        )
    loss = sin(phi_hi / 2) ** 2
    # a'=(q-1)(5q-1)/(4(q+1)^4). Bound the adverse derivative of log transmitted power.
    derivative_upper = (q1 - 1) * (5 * q1 - 1) / (4 * (q0 + 1) ** 4)
    slope = 1 / q1 - 1 / (3 * (1 + q0)) - 4 * derivative_upper * loss / (1 - loss)
    if slope <= 0:
        raise ValueError("Mass ratio monotonicity requires a new bound in this domain")
    prompt = pulsar_rate(star, m0, q0, r1, 0)["reference"] * FS
    slowest = prompt * (1 - 4 * a * (1 - a) * loss)
    return dict(
        slowest_fs_s=slowest,
        outward_upper_fs_s=slowest + 1e-10,
        maximum_wd_time_s=phi_hi / angular,
        minimum_wd_angle_rad=phi_lo,
        maximum_wd_angle_rad=phi_hi,
        maximum_ns_angle_rad=ns_hi,
        minimum_anchor_angle_rad=anchor_lo,
        mass_ratio_log_slope_floor=slope,
    )


@cache
def pulsar_sensitivity():
    band = list(map(float, prior.binary.chime_band()[2]))
    m, q, r = J0348_MASS[0], J0348_RATIO[0], J0348_RADIUS[1]
    output = dict(observed_band_fs_s=band)
    for name, star in models().items():

        def distance(radius):
            return FS * pulsar_rate(star, m, q, radius)["candidate"] - band[0]

        output[name] = dict(
            upper_fs_s=pulsar_bounds(star)["candidate"][1] * FS,
            corner_fs_s=distance(r) + band[0],
            radius_at_band_edge_solar=crossing(distance, 0.025, 0.11),
        )

    def at_frequency(frequency2):
        return (
            FS * pulsar_rate(Response(0.2, frequency2), m, q, r)["candidate"] - band[0]
        )

    output["critical_frequency2_at_corner"] = crossing(at_frequency, 1, 3)
    critical = crossing(
        lambda x: passive_clock_bound(x)["slowest_fs_s"] - band[0], 1, 3
    )
    rounded = passive_clock_bound(TABLE_FREQUENCY2 - 0.0005)
    output["passive_positive_taps"] = dict(
        tabulated_lower_rounding=rounded,
        affine=passive_clock_bound(polytrope(1.5).frequency2),
        critical_frequency2=critical,
        minimum_support_s=passive_clock_bound(critical)["maximum_wd_time_s"],
        minimum_period_extension_fraction=sqrt((TABLE_FREQUENCY2 - 0.0005) / critical)
        - 1,
    )
    return output


def eccentric_factor(e):
    return (1 + 73 * e**2 / 24 + 37 * e**4 / 96) / (1 - e**2) ** 3.5


@cache
def j2222():
    data = json.loads((HERE / "j2222.json").read_text())
    wd, wd_sd = data["wd_mass_solar"]
    ns, ns_sd = data["pulsar_mass_solar"]
    days, days_sd = data["days"]
    period = days * prior.binary.DAY
    e_str, e_sd_str = data["eccentricity"]
    e, e_sd = map(float, data["eccentricity"])
    stars = polytrope(1.5).response, LEGACY
    row = impedance.circular(
        period, wd, ns, data["adopted_wd_radius_solar"], prior.NS_RADIUS, stars=stars
    )
    weights, tail = response.weights(e_str)
    power = fsum(
        w * abs(impedance.transfer(period, wd, ns, *row["times_s"], harmonic=n)) ** 2
        for n, w in enumerate(weights, 1)
    )
    # Score the midpoint of the finite harmonic enclosure. All remaining power lies in [0,tail].
    nominal = dict(
        masses=[wd, ns],
        period_s=period,
        times_s=row["times_s"],
        candidate=row["directional"] * eccentric_factor(e) * (power + tail / 2),
        reference=row["reference"] * eccentric_factor(e),
    )
    p_lo, p_hi = [(days + sign * 2 * days_sd) * prior.binary.DAY for sign in (-1, 1)]
    masses = ((wd - 2 * wd_sd, wd + 2 * wd_sd), (ns - 2 * ns_sd, ns + 2 * ns_sd))
    radii = data["wd_radius_sensitivity_solar"], prior.NS_RANGE
    fast = impedance.bounds(p_lo, masses, radii, stars=stars)["reference"][
        0
    ] * eccentric_factor(e + 2 * e_sd)
    slow = impedance.bounds(p_hi, masses, radii, stars=stars)["reference"][
        1
    ] * eccentric_factor(e - 2 * e_sd)
    # Cover the slower, uniform-fluid period as well as either index-1.5 period.
    times = [
        material.kelvin_time(m[0], r[1] * material.SOLAR_RADIUS)
        for m, r in zip(masses, radii, strict=True)
    ]
    weights, tail = response.weights(e_str, str(2 * e_sd))
    beta = impedance.share_range(*masses)[1]
    loss = tail + fsum(
        w * min(1, 4 * beta * (pi * n * max(times) / p_lo) ** 2)
        for n, w in enumerate(weights, 1)
    )
    outer = dict(candidate=(fast, slow * (1 - loss)), reference=(fast, slow))
    obs = data["apparent"][0] - data["shklovskii"][0] - data["galactic"][0]
    sd = data["intrinsic_published"][1]
    result = prior.range_score(
        "j2222-structured-radiation",
        data["source"],
        "Use Guo et al. Shapiro-only masses and motion-corrected orbital decay within two published errors, with eccentric harmonics and negligible spin work.",
        Reading("Intrinsic change of the 2.446-day orbit", obs, sd),
        (obs - 2 * sd, obs + 2 * sd),
        nominal,
        outer,
        [],
        FS,
        "fs/s orbital period derivative",
    )
    uniform = Response(0.4, 0.8)
    locked = impedance.bounds(
        p_lo, masses, radii, spin_max=1, stars=(uniform, uniform)
    )["reference"][0]
    result.update(
        maximum_delay_effect_fs_s=abs(fast) * FS * loss,
        maximum_spin_effect_fs_s=FS
        * abs(locked * eccentric_factor(e + 2 * e_sd) - fast),
        alternative_intrinsic_fs_s={
            key: data["apparent"][0] - data["shklovskii"][0] - g
            for key, g in data["galactic_alternatives_table7"].items()
        },
        source_inputs=data,
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    out = parser.parse_args().out
    out.mkdir(parents=True, exist_ok=True)
    star = polytrope(1.5).response
    period, _, _ = eclipse_inputs()
    report = dict(
        cases=[j0651(), j0348(), j2222()],
        eclipse_controls={
            name: linked_eclipse(period, body, 0.262) for name, body in models().items()
        },
        pulsar_sensitivity=pulsar_sensitivity(),
        eclipse_ablation={
            name: linked_eclipse(period, body, 0.262)
            for name, body in (
                ("spin_only", Response(star.inertia, LEGACY.frequency2)),
                ("period_only", Response(LEGACY.inertia, star.frequency2)),
            )
        },
        joint_optical_examples=optical_witnesses(star),
        fixed_geometry_velocity_test=orbit.forecast(stars=(star, star)),
        j1012_controls=[
            prior.j1012(key, stars=(star, LEGACY), case_prefix="j1012-structure-")
            for key in ("vlbi", "epta")
        ],
        profiles={
            n: dict(**asdict(polytrope(n)), frequency2=polytrope(n).frequency2)
            for n in (0, 1, 1.5, 2, 2.5, 3)
        },
    )
    (out / "orbits.json").write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    main()
