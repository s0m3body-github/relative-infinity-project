"""Published two-photon Ramsey shifts and the independently calibrated early-bath test."""

import json
from fractions import Fraction as F
from math import asin, hypot, pi
from pathlib import Path

from simulator.comparison import Reading, Score, paired_report

from ..records import HERE
from . import photons as light
from .oscillator import phase_cell_error

HOT, AMBIENT, COLLECTION = 876, 353, F(".136")
# Hollberg and Hall (1984), Fig. 3 and unheated control, quoted in laser Hz.
HOT_SHIFT, HOT_ERROR, DARK_SHIFT, DARK_ERROR = 1400, 310, -48, 215


def cosmic_test():
    f = json.loads((HERE / "forecasts.json").read_text(), parse_float=F)[
        "galaxy electron"
    ]
    value, error = f["central"], f["input_errors"]
    z = value["z_visibility"]
    t = light.T0 * (1 + z)
    target = (value["q"] - 1) * light.MASS_EV
    predicted = light.thermal_energy(t)
    # Carry the common offset between the hot and unheated chopper runs.
    # 2.4 one-sided standard errors per measured endpoint; even perfectly
    # anticorrelated run errors cannot give a contrast error above their sum.
    k = F("2.4")
    contrast_upper = HOT_SHIFT - DARK_SHIFT + k * (HOT_ERROR + DARK_ERROR)
    lower_collection = COLLECTION / 2  # explicit conservative optical sensitivity
    lab_upper = 2 * light.H_EV_S * contrast_upper / lower_collection
    z_hi = z + k * error["z_visibility"]
    t_hi = light.T0 * (1 + z_hi)
    target_lo = (value["q"] - k * error["q"] - 1) * light.MASS_EV
    # The preceding archive tabulates the release / photon density at z=50.
    deposit_lower = (
        (value["delta_rho_over_photons"] - k * error["delta_rho_over_photons"])
        * 51
        / (1 + z_hi)
    )
    f_low, f_high, f_band = light.band_fraction(
        "2.8",
        6,
        hot=HOT,
        cold=AMBIENT,
        cosmic=t_hi,
        lab_eV_upper=lab_upper,
        target_eV=target_lo,
        deposit_to_photons=deposit_lower,
    )
    transfer = (t_hi**2 - light.T0**2) / (HOT**2 - AMBIENT**2)
    when_half = ((float((1 + z) ** 2 + 1)) / 2) ** 0.5 - 1
    return {
        "temperature_K": float(t),
        "target_eV": float(target),
        "reversible_work_eV": [float(x) for x in predicted],
        "minimum_strength_at_central_target": float(target / predicted[1]),
        "lab_upper_eV_full_bath_contrast": float(lab_upper),
        "lab_upper_cosmic_eV_for_T2": float(lab_upper * transfer),
        "conservative_target_eV": float(target_lo),
        "conservative_cosmic_temperature_K": float(t_hi),
        "minimum_deposit_photon_ratio": float(deposit_lower),
        "upper_share_below_2p8_eV": float(f_low),
        "upper_share_above_6_eV": float(f_high),
        "minimum_share_between_2p8_and_6_eV": float(f_band),
        "half_return_redshift_for_T2": when_half,
        "fraction_at_methanol_for_T2": float(
            ((1 + F(".88582")) ** 2 - 1) / ((1 + z) ** 2 - 1)
        ),
    }


def report():
    lo, hi = light.laser_shift(HOT, AMBIENT, COLLECTION)
    primary = float((lo + hi) / 2)
    analytic = (
        float(
            COLLECTION
            * light.ALPHA
            * light.KB**2
            * (HOT**2 - AMBIENT**2)
            / (6 * light.MASS_EV * light.H_EV_S)
        )
        * pi
    )
    data = [
        Reading(
            "876 K chopper open minus blocked, laser frequency", HOT_SHIFT, HOT_ERROR
        ),
        Reading("unheated source, same chopper comparison", DARK_SHIFT, DARK_ERROR),
    ]

    def score(p):
        standardized = [(p - HOT_SHIFT) / HOT_ERROR, -DARK_SHIFT / DARK_ERROR]
        peak = max(map(abs, standardized))
        return Score([p, 0.0], peak <= 1.96, {"max_abs_standard_errors": peak})

    r = paired_report(
        "rubidium-thermal-photon-work",
        "Hollberg and Hall (1984), Fig. 3 and unheated scan.",
        "Both signed shifts within 1.96 published measurement standard errors at nominal optical collection.",
        "Free-electron thermal ponderomotive shift",
        "Hz at the two-photon laser",
        data,
        score(primary),
        score(analytic),
        family="Thermal atomic spectroscopy",
    )
    r.update(
        optical_collection=float(COLLECTION),
        numerical_interval_Hz=[float(lo), float(hi)],
        cosmic_transfer=cosmic_test(),
        pooled_slope_vs_nominal_approx=0.70,
    )
    return r


BENCHMARK = "1e-29 d=16"


def oscillator_trial():
    return json.loads(Path(__file__).with_name("oscillator-results.json").read_text())[
        BENCHMARK
    ]


def hydrogen():
    """Compare the galaxy calibration with the corrected high-redshift molecular spectrum."""
    trial = oscillator_trial()
    c, e = trial["central"], trial["external_errors"]
    obs, se = -9.5, hypot(5.4, 5.3)
    lo = c["hydrogen_lo_ppm"] - 1.96 * e["hydrogen_lo_ppm"]
    hi = c["hydrogen_hi_ppm"] + 1.96 * e["hydrogen_hi_ppm"]

    def score(p, low, high):
        z = max(abs(low - obs), abs(high - obs)) / se
        return Score([p], z <= 1.96, {"largest_endpoint_residual_se": z})

    r = paired_report(
        "quasar-hydrogen-electron-oscillator",
        "Bagdonaite et al. (2015), J1443+2724, corrected 89-line UVES fit.",
        "The full phase envelope widened by 1.96 propagated calibration errors at each end lies inside the measured 1.96-error interval.",
        "Fixed proton-to-electron mass ratio",
        "ppm in absorber mu / laboratory mu minus one",
        [Reading("J1443+2724, z = 4.224", obs, se)],
        score(c["hydrogen_ppm"], lo, hi),
        score(0.0, 0.0, 0.0),
        family="Molecular absorption",
    )
    r.update(
        benchmark=BENCHMARK,
        phase_and_calibration_envelope_ppm=[lo, hi],
        statistical_error_ppm=5.4,
        wavelength_systematic_ppm=5.3,
    )
    return r


def clock():
    """Score the specified homogeneous present phase, and show its independent uncertainty."""
    trial = oscillator_trial()
    c = trial["central"]
    obs, se = -3.1, 3.4
    drift = c["clock_drift_yr"] * 1e17

    def score(p):
        z = (p - obs) / se
        return Score([p], abs(z) <= 1.96, {"nominal_signed_residual_se": z})

    r = paired_report(
        "ytterbium-drift-electron-oscillator",
        "Lange et al. (2021), Table I and Fig. 3, E3/caesium frequency-ratio drift.",
        "Nominal galaxy-calibrated phase at the specified mass, curvature and central external inputs within 1.96 measured standard errors.",
        "Fixed constants",
        "10^-17 per year in log(E3/Cs)",
        [Reading("Yb+ electric octupole / Cs hyperfine", obs, se)],
        score(drift),
        score(0.0),
        family="Optical and microwave clock comparison",
    )
    # On a fixed present field-energy ellipse with angle theta, the drift is
    # -D sin(2 theta)/(1 + A cos(theta)^2). This is its exact angular CDF.
    peak = c["clock_abs_ceiling_yr"] * 1e17
    a = c["hydrogen_hi_ppm"] * 1e-6

    def angular_cdf(t):
        arg = t * (1 + a / 2) / hypot(peak, t * a / 2)
        return 0.5 + asin(max(-1.0, min(1.0, arg))) / pi

    D = F(str(c["clock_abs_ceiling_yr"]))
    A = F(str(c["hydrogen_hi_ppm"])) / 10**6
    e = trial["external_errors"]
    _, widened = phase_cell_error(
        D + F("1.96") * F(str(e["clock_abs_ceiling_yr"])),
        A + F("1.96e-6") * F(str(e["hydrogen_hi_ppm"])),
        64,
    )

    r.update(
        benchmark=BENCHMARK,
        phase_angle_share_at_nominal_density=angular_cdf(obs + 1.96 * se)
        - angular_cdf(obs - 1.96 * se),
        hubble_displacements_drift_per_yr=[
            trial["displacements"][n]["clock_drift_yr"] for n in ("H0 -1", "H0 +1")
        ],
        phase_independent_abs_ceiling_per_yr=c["clock_abs_ceiling_yr"],
        equal_phase_sectors={
            "32_worst_error_at_least_per_yr": float(phase_cell_error(D, A, 32)[0]),
            "64_worst_error_at_most_per_yr": float(phase_cell_error(D, A, 64)[1]),
            "64_widened_amplitude_upper_per_yr": float(widened),
        },
    )
    return r
