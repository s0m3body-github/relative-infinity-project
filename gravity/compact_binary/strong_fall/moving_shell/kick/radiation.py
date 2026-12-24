"""Circular-binary tests of a single outgoing clock-rate field at fixed static strength."""

from fractions import Fraction as F

from gravity.compact_binary.j0651 import records as eclipses
from gravity.radiation.hajduch_binary import period_change
from gravity.spherical_collapse.exterior.interval import I
from gravity.static_fields.finite_gravity import rational
from simulator.comparison import Reading, Score, paired_report

from . import optical

DAYS = "0.3547907398724"
FEMTO = 10**15
FREIRE = "https://arxiv.org/abs/1205.1450"
VAGLIO = "https://doi.org/10.1103/7j1h-8vf2"
OPTICAL = "https://arxiv.org/abs/1204.3948"
ECLIPSES = "https://whitedwarf.org/theses/hermes.pdf#page=113"


def six_axis_mean_square(moment):
    """Mean squared directional quadrupole on the six antipodal axes of an icosahedron."""
    if len(moment) != 3 or any(len(row) != 3 for row in moment):
        raise ValueError("Use a symmetric three-dimensional moment")
    J = tuple(tuple(rational(v) for v in row) for row in moment)
    if J != tuple(zip(*J, strict=True)):
        raise ValueError("An orbital quadrupole is symmetric")
    total = F(0)
    for i, j in ((0, 1), (1, 2), (2, 0)):
        mean = (J[i][i] + J[j][j]) / 2
        difference = (J[j][j] - J[i][i]) / 2
        # In each plane the two normalized projections are mean +
        # (difference ± 2 J_ij)/sqrt(5). The remaining radical telescopes over the cycle.
        total += mean**2 + (difference**2 + 4 * J[i][j] ** 2) / 5
    return total / 3


def circular_fraction():
    """Use a trace-free circular source moment diag(1,-1,0) in its principal axes."""
    scalar = six_axis_mean_square(((1, 0, 0), (0, -1, 0), (0, 0, 0))) / 4
    tensor = F(2, 5)
    return scalar / tensor


def tensor_decay(days, white_dwarf, mass_ratio):
    companion, ratio = F(white_dwarf), F(mass_ratio)
    return I(*period_change(days, 0, companion, ratio * companion, "1e-25"))


def scalar_decay(days, white_dwarf, mass_ratio):
    return tensor_decay(days, white_dwarf, mass_ratio) * circular_fraction()


def midpoint(interval):
    return float((interval.low + interval.high) / 2)


def pulsar_report():
    # The 2012 analysis supplies a corrected posterior. The 2026 reduction supplies
    # component marginals. Their sum of standard deviations covers any covariance.
    observations = [
        Reading("Freire et al. 2012, intrinsic", -25.9, 3.2),
        Reading(
            "Vaglio et al. 2026, noise marginalized and corrected",
            -18.2 - 9.3 + 0.30,
            2.5 + 0.6 + 0.03,
        ),
    ]
    nuisance = 1.6  # Absolute allowance for binary mass loss and WD tides (fs/s).
    lower = max(r.value - 2 * r.standard_error - nuisance for r in observations)
    upper = min(r.value + 2 * r.standard_error + nuisance for r in observations)
    tensor = midpoint(tensor_decay(DAYS, ".181", "8.1") * FEMTO)
    # Magnitude increases with both the companion mass and the ratio at fixed period.
    t_low = float((tensor_decay(DAYS, ".197", "8.5") * FEMTO).low)
    t_high = float((tensor_decay(DAYS, ".167", "7.7") * FEMTO).high)

    def score(fraction):
        lo, hi = t_low * fraction, t_high * fraction
        return Score(
            [tensor * fraction] * len(observations),
            max(lo, lower) <= min(hi, upper),
            {
                "two_error_mass_low": lo,
                "two_error_mass_high": hi,
                "timing_common_low": lower,
                "timing_common_high": upper,
                "minimum_gap_fs_s": max(lo - upper, lower - hi, 0.0),
            },
        )

    fraction = float(circular_fraction())
    result = paired_report(
        "j1738-scalar-radiation",
        VAGLIO,
        "A common predicted decay in the two-marginal-error optical box must intersect both corrected timing bands, each widened by two timing errors and 1.6 fs/s for tides and mass loss.",
        "Circular tensor quadrupole, identical optical masses, orbital period and timing corrections",
        "fs/s intrinsic orbital period derivative",
        observations,
        score(fraction),
        score(1),
        family="General relativity",
    )
    alternatives = {}
    fits = optical.reductions()
    for key, fit in fits["selected"].items():
        alternatives[key] = {
            convention: midpoint(
                scalar_decay(DAYS, ".181", str(fit[convention])) * FEMTO
            )
            for convention in ("q_if_unadjusted", "q_if_already_corrected")
        }
    q_max = max(
        fit[q] + 2 * fit[err]
        for group in ("selected", "all_gemini")
        for fit in fits[group].values()
        for q, err in (
            ("q_if_unadjusted", "q_error_if_unadjusted"),
            ("q_if_already_corrected", "q_error_if_already_corrected"),
        )
    )
    timing_controls = []
    for label, value, err, url in (
        (
            "Ding et al. VLBA distance and Freire timing",
            -26.1,
            3.1,
            "https://doi.org/10.1093/mnras/stac3725",
        ),
        ("EPTA-only 2023 Table 4", -36.0, 7.0, "https://arxiv.org/abs/2306.16224"),
    ):
        timing_controls.append(
            {
                "reduction": label,
                "corrected_fs_s": value,
                "error_fs_s": err,
                "scalar_minus_observed_fs_s": tensor * fraction - value,
                "tensor_minus_observed_fs_s": tensor - value,
                "source": url,
            }
        )
    result.update(
        sources=[OPTICAL, FREIRE, VAGLIO],
        extra_timing_controls=timing_controls,
        model_inputs={
            "orbital_period_days": DAYS,
            "companion_mass_solar": 0.181,
            "companion_two_error_interval": [0.167, 0.197],
            "mass_ratio": 8.1,
            "ratio_two_error_interval": [7.7, 8.5],
        },
        systematics={
            "tides_absolute_fs_s": 1.4,
            "mass_loss_absolute_fs_s": 0.2,
            "freire_apparent_shklovskii_galactic": [-17.0, 8.2, 0.58],
            "vaglio_apparent_shklovskii_galactic": [-18.2, 9.3, -0.30],
            "vaglio_component_sd": [2.5, 0.6, 0.03],
            "vaglio_linear_fit_corrected_fs_s": -16.1 - 9.3 + 0.3,
        },
        optical_amplitude_sensitivity_fs_s=alternatives,
        all_optical_fits_largest_q_at_two_rescaled_errors=q_max,
        strongest_decay_over_optical_reductions_fs_s=midpoint(
            scalar_decay(DAYS, ".197", str(q_max)) * FEMTO
        ),
        # In a hypothetical mixture whose static strengths add and whose energies add independently.
        maximum_scalar_static_fraction_in_linear_mixture=(1 - upper / t_low)
        / (1 - fraction),
        minimum_flux_multiple_of_scalar=upper / (t_low * fraction),
        minimum_companion_mass_at_q_8_5_solar=0.197
        * (upper / (t_low * fraction)) ** (3 / 5),
    )
    return result


def eclipse_report():
    _, journal, period, journal_cal, _ = eclipses.reduction("journal")
    late, cal = eclipses.extended_calibration(period)
    fraction = float(circular_fraction())
    h = eclipses.material_decay(period) * fraction
    pr = F(str(period))
    tensor = midpoint(I(*period_change(pr / eclipses.DAY, 0, ".26", ".50", "1e-25")))
    hs, ts = eclipses.MASS_PDOT_SD * fraction, eclipses.MASS_PDOT_SD

    def score(reduction):
        chi, threshold = reduction["joint_square"], reduction["threshold"]
        return Score(
            reduction["predictions_s"],
            chi <= threshold,
            {"joint_square": chi, "threshold": threshold},
        )

    scalar_late, tensor_late = (
        eclipses.evaluate(cal, h, hs),
        eclipses.evaluate(cal, tensor, ts),
    )
    result = paired_report(
        "j0651-scalar-eclipse",
        ECLIPSES,
        "Eight later eclipse residuals must lie inside the joint 95% timing and shared mass forecast region after four early controls.",
        "Circular tensor quadrupole, identical stellar masses and early timing",
        "s relative to early linear ephemeris",
        [
            Reading(
                f"{r.facility}, day {r.epoch * period / eclipses.DAY:.2f}", v, r.error
            )
            for r, v in zip(late, cal["observed"], strict=True)
        ],
        score(scalar_late),
        score(tensor_late),
        family="General relativity",
    )
    bounds = eclipses.stellar_sensitivity(period)[
        "conservative_mass_radius_spin_pdot_interval"
    ]
    # With a fixed timing covariance chi-square is a convex quadratic in decay. Clip its
    # unconstrained minimum to the entire stellar box. Do not count the mass uncertainty twice.
    inv_d = eclipses.solve_covariance(cal["cov"], cal["d"])
    peak = sum(v * y for v, y in zip(inv_d, cal["observed"], strict=True)) / sum(
        v * d for v, d in zip(inv_d, cal["d"], strict=True)
    )
    best_in_box = max(bounds[0] * fraction, min(bounds[1] * fraction, peak))
    result.update(
        journal_control={
            "records": len(journal),
            "scalar": eclipses.evaluate(journal_cal, h, hs),
            "tensor": eclipses.evaluate(journal_cal, tensor, ts),
        },
        scalar_late=scalar_late,
        tensor_late=tensor_late,
        early_period_s=period,
        scalar_tide_mass_box=[v * fraction for v in bounds],
        best_scalar_in_box=best_in_box,
        best_scalar_in_box_joint_square=eclipses.evaluate(cal, best_in_box, 0)[
            "joint_square"
        ],
        synchronous_scalar=eclipses.evaluate(
            cal,
            eclipses.material_decay(period, spin=1) * fraction,
            eclipses.scenarios(cal, period)["synchronous"]["pdot_sd"] * fraction,
        ),
        sources=["https://arxiv.org/abs/1208.5051", ECLIPSES],
    )
    return result
