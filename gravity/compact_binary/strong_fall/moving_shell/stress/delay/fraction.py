"""One common delayed fraction, including the calibration cost of its compatibility witnesses."""

from cmath import exp
from functools import cache
from math import pi, log10, radians, sin, sqrt

from .. import records as binary
from ...kick import radiation
from . import hot_star, material, records, response


def power_interval(period, taps, betas):
    # The incoming orbital current is common to the two contact paths.
    end = sum(2 * w * exp(-4j * pi * t / period) for t, w in taps[1:])
    delta = end - 1
    a, b = betas
    vertex = min(b, max(a, -delta.real / abs(delta) ** 2)) if delta else a
    values = [abs(1 + v * delta) ** 2 for v in (a, b, vertex)]
    return max(0.0, min(values) - 2e-14), min(1.0, max(values) + 2e-14)


def j0651_central_rates(period):
    """Period derivatives in s/s for the central 2012 stellar inputs and zero spin feedback."""
    eclipses = records.eclipses
    m1, m2 = eclipses.M1, eclipses.M2
    r1, r2 = eclipses.R1, eclipses.R2
    taps = material.contacts(
        m1, m2, r1 * material.SOLAR_RADIUS, r2 * material.SOLAR_RADIUS
    )
    prompt = eclipses.material_decay(period, m1, m2, r1, r2)
    return {
        name: prompt * sum(power_interval(period, taps, (share, share))) / 2
        for name, share in (("quarter", 0.25), ("half", 0.5), ("prompt", 0.0))
    }


def multiply(value, band):
    return sorted(value * x for x in band)


def inside(pred, obs):
    return dict(
        predicted=pred, accepted=obs, inside=obs[0] <= pred[0] and pred[1] <= obs[1]
    )


@cache
def compatibility(
    *,
    beta=(0.24, 0.26),
    j_mass=0.169,
    j_ratio=11.57,
    hot_radius=0.144,
    eclipse_star=(0.26, 0.50, 0.0371, 0.0142, 0)
):
    beta = tuple(beta)
    pj = float(binary.PDAYS) * binary.DAY

    def original(m, q, interval):
        ta = material.contacts(
            m, m * q, material.gravity_radius(m, 6.035), 12000 / records.geometry.C
        )
        return multiply(
            binary.material(binary.PDAYS, str(m), str(q)),
            power_interval(pj, ta, interval),
        )

    tests = {}
    measured = list(map(float, binary.chime_band()[2]))
    tests["j0348_fs"] = inside(original(j_mass, j_ratio, beta), measured)
    ps = float(radiation.DAYS) * binary.DAY
    ta = material.contacts(
        0.181, 8.1 * 0.181, 0.037 * material.SOLAR_RADIUS, 12000 / records.geometry.C
    )
    timing = radiation.pulsar_report()["metrics"]
    tests["j1738_fs"] = inside(
        multiply(
            binary.material(radiation.DAYS, ".181", "8.1"), power_interval(ps, ta, beta)
        ),
        [timing["timing_common_low"], timing["timing_common_high"]],
    )
    ec = records.eclipses
    _, _, p, jcal, _ = ec.reduction("journal")
    _, late = ec.extended_calibration(p)
    m1, m2, r1, r2, spin = eclipse_star
    ta = material.contacts(
        m1, m2, r1 * material.SOLAR_RADIUS, r2 * material.SOLAR_RADIUS
    )
    rates = multiply(ec.material_decay(p, *eclipse_star), power_interval(p, ta, beta))
    squares = [ec.evaluate(late, v, 0)["joint_square"] for v in rates]
    # The squared residual is a convex quadratic in the rate. Its maximum is at an endpoint.
    tests["j0651_late_square"] = inside(
        [material.best_timing(late, *rates)["joint_square"], max(squares)],
        [0.0, ec.THRESHOLD[8]],
    )

    def star(r):
        q, s = 0.395, 0.280
        ta = [
            (0.0, 0.5),
            (sqrt(5 * (1 + q) * r**3 / 4), 0.5 * q / (1 + q)),
            (sqrt(5 * (1 + 1 / q) * s**3 / 4), 0.5 / (1 + q)),
        ]
        band = power_interval(1.0, ta, beta)
        grav = sorted(
            log10(
                hot_star.gravity_from_decay(
                    float(hot_star.P), q, r, -float(hot_star.LOSS), h
                )
            )
            for h in band
        )
        k2 = sorted(
            (float(hot_star.LOSS) * (1 + q) ** 2 / q * 5 / (192 * pi * h)) ** 0.2
            * hot_star.C
            / 1000
            * sin(radians(84.146))
            / (1 + q)
            for h in band
        )
        return grav, k2

    g, k2 = star(hot_radius)
    tests["j1539_log_g"] = inside(g, [7.63, 7.87])
    tests["j1539_K2_km_s"] = inside(k2, [961 - 2 * 139, 961 + 2 * 178])
    tests["j1539_K1_km_s"] = inside([0.395 * k for k in k2], [0, 292 + 2 * 254])
    tmax = material.kelvin_time(1.0, 30000 / records.geometry.C)

    def ns_band(days, e):
        ws, tail = response.weights(str(e))
        # For any nonnegative mixture within L the phase spread loss is at most (n omega L/2)^2.
        return 1 - tail - (len(ws) * pi * tmax / (days * 86400)) ** 2, 1.0

    for name in ("b1913", "j1757"):
        (days, _), (e, _), _, _ = records.orbit(name)
        pred = multiply(records.radiation_inputs(name)["central"], ns_band(days, e))
        if name == "b1913":
            tests["b1913_fs"] = inside(pred, [-2406.0, -2390.0])
        else:
            ext = records.kinematic(records.table("galaxy.csv")[300], 0, (-4.46, -2.8))
            tests["j1757_apparent_fs"] = inside(
                [v + ext for v in pred], [-5286.0, -5278.0]
            )
    a, _, days, e, tilt = binary.AXES
    rate = -radiation.midpoint(binary.projected_decay(a, "1.51481", days, e, tilt))
    tests["j0737_picos"] = inside(
        multiply(rate, ns_band(float(days), e)), [-1.247940, -1.247624]
    )
    return dict(
        fraction=beta,
        interval_tests=tests,
        central_j0348_fs=original(0.172, 11.70, beta),
        best_to_worst_central_j0348_any_fraction=original(0.172, 11.70, (0.0, 1.0)),
        central_j1539_log_g=star(0.139)[0],
        journal_square_lower=material.best_timing(jcal, *rates)["joint_square"],
        j0348_input=dict(mass=j_mass, q=j_ratio, log_g=6.035),
        j1539_hot_radius_over_a=hot_radius,
        j0651_stellar_input=eclipse_star,
        j0651_primary_velocity_km_s=(2 * pi * material.SOLAR_TIME / p) ** (1 / 3)
        * m2
        / (m1 + m2) ** (2 / 3)
        * records.geometry.C
        / 1000
        * sin(radians(84.4)),
        j0651_primary_log_g=log10(
            100
            * records.geometry.C
            * material.SOLAR_TIME
            * m1
            / (r1 * material.SOLAR_RADIUS) ** 2
        ),
        j1757_kpc=15.0,
        j0737_companion_axis_seconds=1.51481,
        j0651_late_pdot=rates,
    )
