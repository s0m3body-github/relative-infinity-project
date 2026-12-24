"""One fluid-mode cycle per body, with coherent contacts and explicit local work."""

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import ceil, floor, pi, sin, sqrt

from gravity.compact_binary.j0651 import records as eclipses
from simulator.comparison import Reading, Score, paired_report
from .. import records as binary
from ..spectra import records as spectra
from ...kick import radiation
from . import records, response

SOLAR_TIME = eclipses.T_SUN
SOLAR_RADIUS = eclipses.R_SUN_SECONDS
KELVIN = "https://doi.org/10.1093/mnras/stac3405"
J0651 = "https://arxiv.org/abs/1208.5051"


def line_step(taps, right, left, current):
    """Advance the two streams by one link. Fluxes use half the squared amplitude."""
    if (
        len(taps) != len(right) + 1
        or len(right) != len(left)
        or any(t < 0 for t in taps)
        or sum(taps) != 1
    ):
        raise ValueError("A normalized source contact list needs two states per link")
    r = [F(0), *right]
    l = [*left, F(0)]
    work = F(0)
    for k, tap in enumerate(taps):
        drive = F(tap) * current
        work += drive * (r[k] + l[k] + drive)
        r[k] += drive
        l[k] += drive
    return tuple(r[:-1]), tuple(l[1:]), work, (r[-1] ** 2 + l[0] ** 2) / 2


def kelvin_time(mass, radius):
    if mass <= 0 or radius < 0:
        raise ValueError(
            "Use positive mass in Suns and nonnegative radius in light seconds"
        )
    return 2 * pi * sqrt(5 * radius**3 / (4 * SOLAR_TIME * mass))


def power(e, period, taps):
    if abs(sum(p for t, p in taps) - 1) > 1e-14 or any(min(t, p) < 0 for t, p in taps):
        raise ValueError("Use normalized nonnegative contacts")
    low = high = 1.0
    for (a, p), (b, q) in combinations(taps, 2):
        l, h = response.transmission(e, period, abs(a - b))
        low -= 4 * p * q * (1 - l)
        high -= 4 * p * q * (1 - h)
    return max(0.0, low), min(1.0, high)


def contacts(m1, m2, r1, r2):
    return [
        (0.0, 0.5),
        (kelvin_time(m1, r1), m2 / (2 * (m1 + m2))),
        (kelvin_time(m2, r2), m1 / (2 * (m1 + m2))),
    ]


def gravity_radius(mass, g):
    return sqrt(SOLAR_TIME * mass * records.geometry.C / (10**g / 100))


def dwarf_prediction(days, m, q, g, ns_km=12.0):
    taps = contacts(m, m * q, gravity_radius(m, g), ns_km * 1000 / records.geometry.C)
    t = sum(power("0", float(days) * binary.DAY, taps)) / 2
    return dict(
        decay_fs=binary.material(days, str(m), str(q)) * t,
        power=t,
        wd_seconds=taps[1][0],
        ns_seconds=taps[2][0],
        mass=m,
        ratio=q,
        log_g=g,
    )


def loss_range(cycles):
    """Min/max of sin²(pi*x) on a whole interval; include interior extrema."""
    a, b = cycles
    lo, hi = sorted((sin(pi * a) ** 2, sin(pi * b) ** 2))
    if ceil(a) <= floor(b):
        lo = 0.0
    if ceil(a - 0.5) <= floor(b - 0.5):
        hi = 1.0
    return max(0.0, lo - 1e-13), min(1.0, hi + 1e-13)


def circular_box(period, ta, tb, fraction, beta=0.5):
    """Two finite stellar times; fraction of the delayed amplitude assigned to body one."""
    f, g = fraction
    pairs = (
        (ta, f, g),
        (tb, 1 - g, 1 - f),
        (
            (ta[0] - tb[1], ta[1] - tb[0]),
            min(f * (1 - f), g * (1 - g)),
            0.25 if f <= 0.5 <= g else max(f * (1 - f), g * (1 - g)),
        ),
    )
    low = high = 1.0
    for ((a, b), c, d), weight in zip(
        pairs, (4 * beta * (1 - beta), 4 * beta * (1 - beta), 4 * beta**2), strict=True
    ):
        l, h = loss_range((2 * a / period, 2 * b / period))
        low -= weight * d * h
        high -= weight * c * l
    return max(0.0, low - 1e-13), min(1.0, high + 1e-13)


@cache
def j0348_report():
    days = binary.PDAYS
    forecast = dwarf_prediction(days, 0.172, 11.70, 6.035)
    mlo, mhi, qlo, qhi = 0.166, 0.178, 11.44, 11.96
    glo, ghi = 6.035 - 2 * (0.032 + 0.06), 6.035 + 2 * (0.032 + 0.06)
    period = float(days) * binary.DAY
    times = [
        kelvin_time(m, gravity_radius(m, g)) for m, g in product((mlo, mhi), (glo, ghi))
    ]
    low, high = circular_box(
        period,
        (min(times), max(times)),
        (0, kelvin_time(mlo * qlo, 30000 / records.geometry.C)),
        (qlo / (1 + qlo), qhi / (1 + qhi)),
    )
    original = binary.chime_report()
    measured = original["metrics"]["observed_low"], original["metrics"]["observed_high"]
    # Show a simultaneous, attainable calibration inside the measurement band.
    witness = dwarf_prediction(days, 0.172, 11.57, 6.035)
    allowed = measured[0] <= witness["decay_fs"] <= measured[1]
    ref = binary.band_score(
        binary.standard(days, ".172", "11.70"),
        [
            binary.standard(days, ".178", "11.96"),
            binary.standard(days, ".166", "11.44"),
        ],
        measured,
    )
    score = binary.band_score(
        forecast["decay_fs"],
        (ref.metrics["forecast_low"] * high, ref.metrics["forecast_high"] * low),
        measured,
    )
    trial = Score(score.predictions, allowed, score.metrics)
    obs = float(binary.chime_band()[1])
    result = paired_report(
        "j0348-material-delay",
        binary.CHIME,
        "An attainable calibration must intersect the corrected radio band within the original two-marginal-error optical box, allowing the reported gravity systematics.",
        "Prompt GR quadrupole with the same 2013 optical mass, mass ratio and timing corrections",
        "fs/s orbital period derivative",
        [Reading("Corrected combined timing", obs, 7)],
        trial,
        ref,
        family="General relativity",
    )
    alternative = spectra.fits()["primary"]
    result.update(
        nominal=forecast,
        witness=witness,
        power_box=[low, high],
        material_time_box_s=[min(times), max(times)],
        spectrum_control=dwarf_prediction(
            days,
            alternative["mass"],
            binary.optical.velocities()["ratio"],
            alternative["physical_log_g"],
        ),
        sources=[binary.CHIME, binary.VLT, KELVIN],
    )
    return result


def eclipse_orbit(period, values, spin):
    a, b, r, s = values
    taps = contacts(a, b, r * SOLAR_RADIUS, s * SOLAR_RADIUS)
    fraction = sum(power("0", period, taps)) / 2
    return fraction * eclipses.material_decay(period, a, b, r, s, spin), fraction


def eclipse_enclosure(period, box, beta=0.5, time_scale=1.0):
    (a, b), (c, d), (r, s), (t, u) = box
    times = (time_scale*kelvin_time(b, r * SOLAR_RADIUS), time_scale*kelvin_time(a, s * SOLAR_RADIUS))
    other = (time_scale*kelvin_time(d, t * SOLAR_RADIUS), time_scale*kelvin_time(c, u * SOLAR_RADIUS))
    lo, hi = circular_box(period, times, other, (c / (c + b), d / (d + a)), beta)
    sep = (SOLAR_TIME * (a + c) * (period / (2 * pi)) ** 2) ** (1 / 3)
    feedback = (
        0.6
        * (b + d)
        * ((s * SOLAR_RADIUS) ** 2 / c + (u * SOLAR_RADIUS) ** 2 / a)
        / sep**2
    )
    return (
        hi * eclipses.material_decay(period, b, d) / (1 - feedback),
        lo * eclipses.material_decay(period, a, c),
    )


def profile_ranges(
    period, errors, pieces, beta=0.5, *, masses=((0.26, 0.04), (0.50, 0.04)), time_scale=1.0
):
    if not time_scale > 0:
        raise ValueError("The material time scale must be positive.")
    ranges = []
    for center, sd in (*masses, (0.0371, 0.0012), (0.0142, 0.0010)):
        pts = [center + errors * sd * (2 * i / pieces - 1) for i in range(pieces + 1)]
        ranges.append(list(zip(pts, pts[1:])))
    min_rate, max_rate = 0.0, -float("inf")
    for box in product(*ranges):
        lo, hi = eclipse_enclosure(period, box, beta, time_scale)
        min_rate = min(min_rate, lo)
        max_rate = max(max_rate, hi)
    return min_rate, max_rate


def best_timing(cal, lo, hi):
    # The joint residual is quadratic in the one signed period derivative.
    d = cal["d"]
    cov = cal["cov"]
    h = eclipses.solve_covariance(cov, d)
    best = sum(v * y for v, y in zip(h, cal["observed"])) / sum(
        v * x for v, x in zip(h, d)
    )
    return eclipses.evaluate(cal, min(hi, max(lo, best)), 0)


@cache
def j0651_report():
    _, journal, period, jcal, _ = eclipses.reduction("journal")
    late, cal = eclipses.extended_calibration(period)
    central = (0.26, 0.50, 0.0371, 0.0142)
    h, f = eclipse_orbit(period, central, 0)
    gr = eclipses.material_decay(period)
    band = profile_ranges(period, 1, 6)
    best = best_timing(cal, *band)
    target = best["threshold"]
    if best["joint_square"] <= target:
        raise ArithmeticError(
            "Need an attainable one-error witness or a tighter enclosure"
        )
    # At original central masses the prompt reference passes with timing errors alone.
    grfit = eclipses.evaluate(cal, gr, 0)
    hfit = eclipses.evaluate(cal, h, 0)
    wider = (0.34, 0.58, 0.0347, 0.0162)
    rate, _ = eclipse_orbit(period, wider, 0)
    wide = eclipses.evaluate(cal, rate, 0)
    result = paired_report(
        "j0651-material-delay",
        J0651,
        "Eight later eclipses must admit a joint squared timing residual at most 15.5073 over the one-marginal-error stellar box and zero-to-synchronous spin. Four earlier eclipses calibrate the shared clock.",
        "Prompt GR quadrupole with identical masses, radii, spin range and calibrated early ephemeris",
        "s relative to early linear ephemeris",
        [
            Reading(f"{r.facility}, day {r.epoch*period/binary.DAY:.2f}", v, r.error)
            for r, v in zip(late, cal["observed"], strict=True)
        ],
        Score(
            hfit["predictions_s"],
            False,
            dict(
                nominal_square=hfit["joint_square"],
                square_lower=best["joint_square"],
                threshold=target,
            ),
        ),
        Score(
            grfit["predictions_s"],
            grfit["joint_square"] <= target,
            dict(witness_square=grfit["joint_square"], threshold=target),
        ),
        family="General relativity",
    )
    # Propagate the material dependence of the rate itself. A fixed absolute
    # published GR mass allowance is a separate sensitivity for this new law.
    gradients = []
    for i, sd in enumerate((0.04, 0.04, 0.0012, 0.001)):
        plus, minus = list(central), list(central)
        plus[i] += sd * 1e-4
        minus[i] -= sd * 1e-4
        gradients.append(
            (eclipse_orbit(period, plus, 0)[0] - eclipse_orbit(period, minus, 0)[0])
            / 2e-4
        )
    independent = sqrt(sum(v * v for v in gradients))
    correlated = sum(map(abs, gradients))

    def mass_needed(spin):
        lo, hi = 0.26, 0.50
        for _ in range(52):
            m = (lo + hi) / 2
            rate, _ = eclipse_orbit(period, (m, *central[1:]), spin)
            if eclipses.evaluate(cal, rate, 0)["joint_square"] > target:
                lo = m
            else:
                hi = m
        return hi

    result.update(
        stellar_error_control=dict(
            gradient_per_error=gradients,
            independent_sd=independent,
            max_linear_sd=correlated,
            independent_square=eclipses.evaluate(cal, h, independent)["joint_square"],
            max_linear_sd_square=eclipses.evaluate(cal, h, correlated)["joint_square"],
            fixed_absolute_1p7e12_square=eclipses.evaluate(
                cal, h, eclipses.MASS_PDOT_SD
            )["joint_square"],
        ),
        primary_mass_at_threshold_fixed_other_inputs=[mass_needed(0), mass_needed(1)],
    )
    result.update(
        nominal_power=f,
        nominal_rate=h,
        period_s=period,
        nominal_contacts=contacts(
            0.26, 0.50, 0.0371 * SOLAR_RADIUS, 0.0142 * SOLAR_RADIUS
        ),
        one_error_decay_outer=band,
        two_error_witness=dict(
            masses_radii=wider, spin=0, rate=rate, chi_square=wide["joint_square"]
        ),
        original_nominal_covariance=dict(
            trial=eclipses.evaluate(cal, h, f * eclipses.MASS_PDOT_SD)["joint_square"],
            reference=eclipses.evaluate(cal, gr, eclipses.MASS_PDOT_SD)["joint_square"],
        ),
        journal=dict(
            count=len(journal),
            threshold=eclipses.THRESHOLD[11],
            trial=eclipses.evaluate(jcal, h, f * eclipses.MASS_PDOT_SD)["joint_square"],
            reference=eclipses.evaluate(jcal, gr, eclipses.MASS_PDOT_SD)[
                "joint_square"
            ],
        ),
        sources=[J0651, radiation.ECLIPSES, KELVIN],
    )
    return result
