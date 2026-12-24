"""Circular timing geometry. Angles are in radians and light times in nanoseconds."""

from itertools import product
from math import asin, atan2, cos, degrees, hypot, pi, radians, sin, tan

from simulator.comparison import Reading, paired_report
from ... import records as binary

MASS_FUNCTION, F_SD = 0.0002867881, 0.0000000020
RATIO, RATIO_SD = 11.70, 0.13
MASSES = (0.172, 0.15510)
AXIS = 0.14097938  # seconds, 2013 timing solution with fixed Shapiro terms
SUN_NS = 4925.49094764  # nominal GM_sun/c^3
PAPER = "https://arxiv.org/abs/1304.6875"
UPDATED = "https://doi.org/10.3847/2041-8213/adc25e"


def tilt(mass, ratio=RATIO, mass_function=MASS_FUNCTION):
    return asin((mass_function * (1 + ratio) ** 2 / mass) ** (1 / 3))


def parameters(mass, ratio=RATIO, mass_function=MASS_FUNCTION):
    return SUN_NS * mass, tan(tilt(mass, ratio, mass_function) / 2)


def series(radius, z, phi, first, last):
    return sum(
        4 * radius * z**k * cos(k * (phi - pi / 2)) / k for k in range(first, last + 1)
    )


def tail(radius, z, last):
    return 4 * radius * z ** (last + 1) / ((last + 1) * (1 - z))


def absorbed(radius, z):
    return 4 * radius * z, 4 * radius * z * z / (AXIS * 1e9)


def magnetic_angle(zeta, slope):
    return atan2(slope * sin(zeta), 1 + slope * cos(zeta)) % pi


def forecast(mass, ratio=RATIO, mass_function=MASS_FUNCTION):
    i = tilt(mass, ratio, mass_function)
    r, z = parameters(mass, ratio, mass_function)
    dx, deta = absorbed(r, z)
    mu = radians(hypot(4.12, 1.12) / 3_600_000) / (365.25 * 86400)
    sd_i = degrees(tan(i) / 3 * hypot(2 * RATIO_SD / (1 + ratio), F_SD / mass_function))
    return dict(
        mass=mass,
        inclination_deg=degrees(i),
        tilt_sd_deg_q_and_f=sd_i,
        h3_ns=r * z**3,
        h4_ns=r * z**4,
        shape=z,
        absorbed_x_ns=dx,
        absorbed_eta=deta,
        kinematic_xdot_envelope=AXIS * mu / tan(i),
        tail_after_12_ns=tail(r, z, 12),
    )


def report():
    base, alternate = map(forecast, MASSES)
    limits = [
        forecast(m, q, f)["h3_ns"]
        for m, q, f in product(
            (0.172 - 0.003 * 2, 0.172 + 0.003 * 2),
            (RATIO - 2 * RATIO_SD, RATIO + 2 * RATIO_SD),
            (MASS_FUNCTION - 2 * F_SD, MASS_FUNCTION + 2 * F_SD),
        )
    ]
    observed, sd = 69.0, 53.0
    nominal = base["h3_ns"]
    score = binary.band_score(
        nominal, (min(limits), max(limits)), (observed - 2 * sd, observed + 2 * sd)
    )
    case = paired_report(
        "j0348-shapiro-inclination",
        PAPER,
        "Propagate the independent optical mass and velocity ratio, then score the third Shapiro harmonic against the published two-error interval.",
        "GR circular weak-field pulse delay on the same mass and orbit",
        "ns orthometric amplitude",
        [Reading("J0348 third Shapiro harmonic", observed, sd)],
        score,
        score,
        family="General relativity",
    )
    case.update(
        primary_mass=base,
        mass_alternative=alternate,
        signed_residual_ns=nominal - observed,
        primary_mass_sd=0.003,
        velocity_ratio=[RATIO, RATIO_SD],
        shared_input="Both paths use the leading weak-field light delay and the Keplerian mass function.",
        sources=[PAPER, UPDATED, "https://arxiv.org/abs/1007.0933"],
    )
    case["metrics"]["nominal"] = nominal
    return case


def parkes_report():
    """Conditional transfer between two published timing reductions of the same orbit."""
    from math import sqrt

    old_r, old_s = 847.18, 0.64546
    z = old_s / (1 + sqrt(1 - old_s * old_s))
    dx_ns, deta = absorbed(old_r, z)
    shift = dx_ns / 1000
    observed = (0.140988 - AXIS) * 1e6
    sd = hypot(1.0, 0.07)
    years_in_seconds = (59470 - 54872 + 1) * 86400  # covers both entire campaigns
    mu_max = radians(hypot(4.12 + 0.14, 1.12 + 0.48) / 3_600_000) / (365.25 * 86400)
    i_min = tilt(0.172 + 0.006, RATIO - 2 * RATIO_SD, MASS_FUNCTION - 2 * F_SD)
    geom_rate = 0.140988 * mu_max / tan(i_min)
    orbit_rate = 2 * 0.140988 * 3.3e-13 / (3 * 0.10242406 * 86400)
    drift = 1e6 * years_in_seconds * (geom_rate + orbit_rate)
    obs_band = (observed - 2 * sd, observed + 2 * sd)
    forecast_band = (shift - drift, shift + drift)
    score = binary.band_score(shift, forecast_band, obs_band)
    source = "https://doi.org/10.3847/1538-4357/aca535"
    result = paired_report(
        "j0348-parkes-projected-axis",
        source,
        "Transfer the 2013 orbit to the 22-arrival Parkes ELL1 reduction using its timing convention and compare at two quoted errors.",
        "GR with the same circular orbit, first light-delay harmonic and secular drift allowance",
        "microseconds change in projected light time",
        [Reading("Parkes minus 2013 fitted projected axis", observed, sd)],
        score,
        score,
        family="General relativity",
    )
    empirical = (2.5 + 2 * 3.3) * 1e-15 * 1e6 * years_in_seconds
    result.update(
        measured_difference_us=observed,
        measured_sd_us=sd,
        conversion_us=shift,
        signed_residual_us=shift - observed,
        conversion_eta=deta,
        assumed_2013_range_ns=old_r,
        assumed_2013_sine=old_s,
        matched_convention_prediction_us=0.0,
        drift_bound_us=drift,
        empirical_drift_control=dict(
            absolute_drift_us=empirical,
            minimum_gap_us=max(obs_band[0] - (shift + empirical), 0),
        ),
        chime_2013_difference_us=(0.14098106 - AXIS) * 1e6,
        parkes_chime_difference_us=(0.140988 - 0.14098106) * 1e6,
        parkes_chime_difference_sd_us=hypot(1.0, 0.33),
        sources=[PAPER, source, UPDATED],
        interpretation="Test of transferring fitted timing parameters between reductions. The full campaign timing covariance and template systematics are outside this model.",
    )
    return result
