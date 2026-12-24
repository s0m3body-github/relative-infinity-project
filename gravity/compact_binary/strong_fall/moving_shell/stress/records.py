"""Binary period changes and eclipse arrivals at independently calibrated exchange strength."""

from fractions import Fraction as F
from functools import cache
from math import asin, cos, degrees, log10, pi, sqrt

from gravity.compact_binary.j0651 import records as eclipses
from gravity.field_equations.hajduch import pi_bounds
from gravity.radiation.hajduch_binary import period_change
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report, rows
from ..kick import radiation
from . import exchange, optical

DOUBLE = "https://arxiv.org/abs/2112.06795"
VLT = "https://arxiv.org/abs/1304.6875"
CHIME = "https://doi.org/10.3847/2041-8213/adc25e"
DAY = eclipses.DAY
FS = 10**15
PDAYS = F(".102424061371")
PI = I(*pi_bounds(10**24))
AXES = tuple(map(F, ("1.415032", "1.5161", ".10225156248", ".0877775", "1.9")))
AXIS_SD = tuple(map(F, (".000001", ".0016", ".00000000005", ".0000009", ".5")))


@cache
def relative_power():
    return float(5 * exchange.quadrupole_coefficient())


def material(days, mass, q):
    return (
        relative_power()
        * eclipses.material_decay(
            float(days) * DAY, float(mass), float(q) * float(mass)
        )
        * FS
    )


def standard(days, mass, q):
    return radiation.midpoint(radiation.tensor_decay(days, mass, q) * FS)


def band_score(nominal, forecast, observed, count=1):
    a, b = forecast
    lo, hi = observed
    gap = max(lo - b, a - hi, 0.0)
    return Score(
        [nominal] * count,
        gap == 0,
        {
            "forecast_low": a,
            "forecast_high": b,
            "observed_low": lo,
            "observed_high": hi,
            "minimum_gap": gap,
        },
    )


def pulsar_report():
    previous = radiation.pulsar_report()
    settings = previous["comparison"]["points"]
    readings = [
        Reading(s["setting"], s["observed"], s["observed_se"]) for s in settings
    ]
    timing = [
        previous["metrics"][k] for k in ("timing_common_low", "timing_common_high")
    ]

    def score(law):
        days = radiation.DAYS
        return band_score(
            law(days, ".181", "8.1"),
            [law(days, ".197", "8.5"), law(days, ".167", "7.7")],
            timing,
            2,
        )

    result = paired_report(
        "j1738-directional-radiation",
        radiation.VAGLIO,
        previous["criterion"],
        previous["standard"]["theory"],
        previous["comparison"]["unit"],
        readings,
        score(material),
        score(standard),
        family="General relativity",
    )
    result.update(
        model_inputs=previous["model_inputs"],
        sources=previous["sources"],
        systematics=previous["systematics"],
    )
    return result


def eclipse_report():
    _, journal, period, journal_cal, _ = eclipses.reduction("journal")
    late, cal = eclipses.extended_calibration(period)
    h = relative_power() * eclipses.material_decay(period)
    ref = radiation.midpoint(
        I(*period_change(F(str(period)) / DAY, 0, ".26", ".50", "1e-25"))
    )

    def evaluate(calibration, trial):
        return eclipses.evaluate(
            calibration,
            h if trial else ref,
            eclipses.MASS_PDOT_SD * (relative_power() if trial else 1),
        )

    def score(trial):
        r = evaluate(cal, trial)
        return Score(
            r["predictions_s"],
            r["joint_square"] <= r["threshold"],
            {k: r[k] for k in ("joint_square", "threshold")},
        )

    result = paired_report(
        "j0651-directional-eclipse",
        radiation.ECLIPSES,
        "Eight later eclipses must meet the joint 95% timing and shared mass forecast after four early controls.",
        "Circular tensor quadrupole with the same stellar masses and timing covariance",
        "s relative to early linear ephemeris",
        [
            Reading(f"{r.facility}, day {r.epoch*period/DAY:.2f}", v, r.error)
            for r, v in zip(late, cal["observed"], strict=True)
        ],
        score(True),
        score(False),
        family="General relativity",
    )
    result.update(
        journal_control={
            "records": len(journal),
            "hajduch": evaluate(journal_cal, True),
            "standard": evaluate(journal_cal, False),
        },
        sources=["https://arxiv.org/abs/1208.5051", radiation.ECLIPSES],
    )
    return result


def projected_decay(a, b, days, e, tilt):
    """Absolute dP/dt in 10^-12 from the two projected light times. Tilt is |90-i| in degrees."""
    a, b, days, e, tilt = map(rational, (a, b, days, e, tilt))
    if min(a, b, days) <= 0 or not 0 <= tilt < 45:
        raise ValueError(
            "Use positive orbit sizes and period and a near-edge-on orientation"
        )
    theta = PI * tilt / 180
    theta2 = theta * theta
    term, total = I(1), I(1)
    for k in range(1, 10):
        term = -term * theta2 / ((2 * k) * (2 * k - 1))
        total += term
    sini = total.hull(total - term * theta2 / (20 * 19))
    speed = 2000 * PI / (days * DAY * sini)
    speed5 = speed * speed * speed * speed * speed
    denom = I(1 - e * e)
    ecc = exchange.eccentric_numerator(e) / (denom * denom * denom * denom.sqrt())
    return (
        192
        * exchange.quadrupole_coefficient()
        * PI
        * speed5
        * a
        * b
        * (a + b) ** 3
        * ecc
        / 1000
    )


def double_reference(a, b, days, e, tilt):
    a, b = float(a), float(b)
    sep = (a + b) / cos(float(tilt) * pi / 180)
    total = (2 * pi / (float(days) * DAY)) ** 2 * sep**3 / eclipses.T_SUN
    return radiation.midpoint(
        I(
            *period_change(
                days, e, str(total * a / (a + b)), str(total * b / (a + b)), "1e-25"
            )
        )
        * 10**12
    )


def double_endpoints():
    ra, rb, rp, re, rt = AXIS_SD
    a, b, p, e, t = AXES
    smallest = (a - 2 * ra, b - 2 * rb, p + 2 * rp, e - 2 * re, t - 2 * rt)
    largest = (a + 2 * ra, b + 2 * rb, p - 2 * rp, e + 2 * re, t + 2 * rt)
    return smallest, largest


def double_report():
    a, b, p, e, _ = AXES
    smallest, largest = double_endpoints()
    timing = (-1.247782 - 2 * 0.000079, -1.247782 + 2 * 0.000079)
    forecast = (
        -float(projected_decay(*largest).high),
        -float(projected_decay(*smallest).low),
    )
    low_any = projected_decay(*smallest[:4], 0)
    result = paired_report(
        "j0737-two-orbits",
        DOUBLE,
        "The two-marginal-error projected-orbit and scintillation box must intersect the corrected timing band at two errors.",
        "Eccentric GR quadrupole using Kepler masses from the same two orbit sizes and inclination",
        "10^-12 s/s orbital period derivative",
        [Reading("Kramer et al. 2021 Eq. 44", -1.247782, 0.000079)],
        band_score(-radiation.midpoint(projected_decay(*AXES)), forecast, timing),
        band_score(
            double_reference(*AXES),
            (double_reference(*largest), double_reference(*smallest)),
            timing,
        ),
        family="General relativity",
    )
    result.update(
        minimum_magnitude_any_inclination=float(low_any.low),
        extra_positive_power_fraction_upper=-timing[0] / float(low_any.low) - 1,
        eclipse_tilt_half_degree=-radiation.midpoint(
            projected_decay(a, b, p, e, F(1, 2))
        ),
        higher_order_reference_shift=-0.0000175,
        apparent=-1.247920,
        external=-0.000168,
        mass_loss=0.000029,
        two_error_calibration_endpoints=[
            list(map(float, x)) for x in (smallest, largest)
        ],
        sources=[
            "https://arxiv.org/abs/astro-ph/0609417",
            "https://arxiv.org/abs/1404.1120",
            DOUBLE,
        ],
    )
    return result


def chime_band():
    period = PDAYS * DAY
    ext = period * (F("1.45e-19") - F("9.77e-20") + F("9.3e-20")) * FS
    obs = -217 - ext
    nuisance = F(".42") + F(".04") + 2 * F(".6e-20") * period * FS
    return ext, obs, (obs - 14 - nuisance, obs + 14 + nuisance)


def common_strength():
    """Disjoint multiplier intervals, using positive magnitudes and outward rational endpoints."""
    small, big = double_endpoints()
    measured = F("1.247782")
    width = 2 * F(".000079")
    double = [
        (measured - width) / projected_decay(*big),
        (measured + width) / projected_decay(*small),
    ]
    _, _, (lo, hi) = chime_band()
    flux_units = FS * 5 * exchange.quadrupole_coefficient()
    weak = -radiation.tensor_decay(PDAYS, ".166", "11.44") * flux_units
    strong = -radiation.tensor_decay(PDAYS, ".178", "11.96") * flux_units
    chime = [-hi / strong, -lo / weak]
    return {"j0348": chime, "j0737": double, "separation": double[0] - chime[1]}


def independent_mass_controls(mass, q):
    # The published x is in light seconds, g in cgs. Lengths below are light seconds.
    period = float(PDAYS) * DAY
    total_seconds = eclipses.T_SUN * mass * (1 + q)
    semi = (total_seconds * (period / (2 * pi)) ** 2) ** (1 / 3)
    sini = 0.14097938 * (1 + q) / semi
    radius = sqrt(eclipses.T_SUN * mass * 299792458 / (10**6.035 / 100))
    h3 = 1e9 * eclipses.T_SUN * mass * (sini / (1 + sqrt(1 - sini * sini))) ** 3
    ell = 1.75 * q * (radius / semi) ** 3 * sini**2
    return {
        "mass_solar": mass,
        "radius_solar": radius / eclipses.R_SUN_SECONDS,
        "inclination_deg": degrees(asin(sini)),
        "orthometric_ns": h3,
        "ellipsoidal_fraction": ell,
        "orthometric_minus_observed_ns": h3 - 69,
        "ellipsoidal_minus_observed": ell - 0.003,
    }


def chime_report():
    period = float(PDAYS) * DAY
    ext, obs, timing = chime_band()
    ext, obs = float(ext), float(obs)
    timing = tuple(map(float, timing))

    def score(law):
        return band_score(
            law(PDAYS, ".172", "11.70"),
            [law(PDAYS, ".178", "11.96"), law(PDAYS, ".166", "11.44")],
            timing,
        )

    result = paired_report(
        "j0348-optical-decay",
        CHIME,
        "With the 2013 optical mass and ratio within two marginal errors, a forecast must intersect the corrected combined radio derivative within two errors and the stated kinematic, tide and mass-loss allowances.",
        "Circular GR quadrupole at the same optical white-dwarf mass and velocity ratio",
        "fs/s intrinsic orbital period derivative",
        [Reading("Saffer et al. combined timing, journal corrections", obs, 7)],
        score(material),
        score(standard),
        family="General relativity",
    )
    pred = material(PDAYS, ".172", "11.70")
    mass_needed = 0.172 * (obs / pred) ** 0.6
    optical_fits = {
        k: optical.velocities(k) for k in ("selected", "all", "night1", "night2")
    }
    grid = {}
    for key, three_d in (
        ("original_atmosphere", False),
        ("3D_table_sensitivity", True),
    ):
        s = optical.stellar_mass(three_d)
        m1, m2 = s["outer_mass_box"]
        q = optical_fits["selected"]["ratio"]
        qsd = optical_fits["selected"]["ratio_sd"]
        s.update(
            nominal_decay=material(PDAYS, s["mass"], q),
            outer_decay_range=[
                material(PDAYS, m2, q + 2 * qsd),
                material(PDAYS, m1, q - 2 * qsd),
            ],
        )
        grid[key] = s
    controls = [independent_mass_controls(m, 11.70) for m in (0.172, mass_needed)]
    # Allow either sign of nonradiative period changes. The independent model errors on the
    # positive parallel and negative perpendicular accelerations can move in opposite directions.
    min_ext = period * (1.45e-19 / 3 - 3 * 9.77e-20 + 9.3e-20) * FS
    max_ext = period * (3 * 1.45e-19 - 9.77e-20 / 3 + 9.3e-20) * FS
    # One attainable point in the alternative stellar model. This checks simultaneous
    # feasibility beyond the separate outer limits of the interpolation rectangle.
    temp, gravity = 10120 - 1.5 * (47 + 90), 6.035 - 1.5 * (0.032 + 0.060)
    m_table, e_table = optical.mass_grid()
    trial_mass = optical.interpolate(
        m_table, log10(temp), gravity
    ) - 1.5 * optical.interpolate(e_table, log10(temp), gravity)
    trial_ratio = (
        optical_fits["selected"]["ratio"] - 1.5 * optical_fits["selected"]["ratio_sd"]
    )
    (row,) = rows(optical.HERE / "gaia.csv")
    if row["source_id"] != "3273288485744249344":
        raise ValueError("Wrong Gaia counterpart")
    slow_3s = material(PDAYS, ".165", "11.31")
    result.update(
        required_companion_mass_at_nominal_ratio=mass_needed,
        required_radius_ratio_at_fixed_g=sqrt(mass_needed / 0.172),
        external_fs_s=ext,
        older_apparent_and_sd=[-273, 45],
        chime_only_apparent_and_sd=[-500, 1200],
        preprint_external_fs_s=period * (9.9e-20 - 2.47e-19 + 9.3e-20) * FS,
        published_wide_mass_three_ratio_errors=[
            material(PDAYS, ".185", "12.09"),
            slow_3s,
        ],
        original_optical_forecast_author_fs_s=[-259.3, 7.8],
        same_spectrum_velocity_controls=optical_fits,
        mass_with_alternative_stellar_grid=grid,
        independent_controls=controls,
        measured_orthometric_ns=[69, 53],
        measured_ellipsoidal_fraction=[0.003, 0.003],
        gaia_source_id=row["source_id"],
        gaia_dr3_parallax_mas=[float(row["parallax"]), float(row["parallax_error"])],
        stellar_grid_feasible_example={
            "temperature": temp,
            "log_g": gravity,
            "mass_solar": trial_mass,
            "ratio": trial_ratio,
            "decay_fs_s": material(PDAYS, trial_mass, trial_ratio),
        },
        parallax_separation_at_2_1_kpc_mas=(sqrt(0.172 / mass_needed) - 1) / 2.1,
        log_g_separation_at_fixed_radius_dex=log10(0.172 / mass_needed),
        timing_band_with_factor_three_galactic_terms=[
            timing[0] - (max_ext - ext),
            timing[1] - (min_ext - ext),
        ],
        selected_raw_velocity=optical.velocities(smear=False),
        independent_distance_requirement="At fixed angular diameter and spectroscopic g, radius and distance scale as sqrt(mass).",
        sources=[
            VLT,
            CHIME,
            "https://doi.org/10.26093/cds/vizier.35570019",
            "https://arxiv.org/abs/1507.01927",
            "https://doi.org/10.1103/PhysRevD.109.123015",
        ],
    )
    return result
