"""Common Stanford placement and physically timed Florence readout checks."""

from dataclasses import replace
from math import pi

import numpy as np

from gravity.tungsten_phase import action, analyse
from gravity.tungsten_phase import apparatus as a
from .. import phase, records
from . import bragg_paths, phase_memory, return_phases, return_validation


CRITICAL = (
    (0.043118634, "upper"),
    (0.089483193, "upper"),
    (-0.002758772, "wide"),
    (0.043118634, "wide"),
)


def common_position(clock, pair_us, kick_us, resolution):
    nt, spatial = {"coarse": (512, 2), "fine": (1024, 4)}[resolution]
    arms, weights, separation = bragg_paths.flight(kick_us * 1e-6, nt)
    baseline = bragg_paths.separation(clock, pair_us / 1000)
    rows = {(r["height"], r["channel"]): r for r in records.calibrated_settings()}
    coefficients, uncertainty, measured, stat, report = [], [], [], [], []
    for h, ch in CRITICAL:
        arm = arms[0 if ch == "wide" else 1]
        co, terms = return_phases.placement_prefixes(
            nt, spatial, h, ch, samples=(weights, arm[0] + h, arm[1] + h, baseline)
        )
        # The detector reads at the final physical knot; it uses no time interpolation.
        error = sum(v for k, v in terms.items() if k != "interpolation_bound_rad")
        p = co[:, -1]
        row = rows[h, ch]
        span = return_phases.ball_span(p) + error
        coefficients.append(p)
        uncertainty.append(error)
        measured.append(row["observed"])
        stat.append(row["se"])
        report.append(
            dict(
                height_m=h,
                channel=ch,
                centre_rad=p[0],
                range_rad=[p[0] - span, p[0] + span],
                measured_rad=row["observed"],
                statistic_se=row["se"],
                published_band_rad=row["trace"],
                error_rad=error,
                error_terms=terms,
                coefficients=p.tolist(),
            )
        )
    bound = return_validation.signed_pair_bound(
        np.array(coefficients),
        np.array(uncertainty),
        np.array(measured),
        np.array(stat),
    )
    return dict(
        clock=clock,
        pair_us=pair_us,
        kick_us=kick_us,
        resolution=resolution,
        baseline_m=baseline,
        wide_separation_at_mirror_m=separation,
        common_radius_m=records.POSITION_SE,
        readings=report,
        **bound
    )


def middle_gate(half_gap_us, resolution):
    """Compare both prefix clocks with quadrature cut at each requested laboratory time."""
    nt, disk = {"coarse": (8000, 64), "fine": (40000, 96)}[resolution]
    setup = replace(a.NOMINAL, half_middle_gap=half_gap_us * 1e-6)
    T, gap = setup.pulse_spacing, setup.half_middle_gap
    table = return_phases.florence_table(setup, disk)
    source = table[0]
    step = T / nt
    t, w = np.array(a.times(setup, nt)).T
    legacy = return_phases.prefix(w * return_phases.florence_rate(setup, t, source))
    fixed, bounds = return_phases.florence_trace(setup, nt, disk, table)
    period, ratio, share = 0.10334497034, 0.025, 0.769504
    omega = pi / period

    def integrate(cut, mode=False):
        result = 0.0
        for left, end in ((0.0, T - gap), (T + gap, 2 * T)):
            right = min(cut, end)
            if right <= left:
                continue
            x, wt = np.array(a.gauss4(left, right, 128)).T
            rate = return_phases.florence_rate(setup, x, source)
            if mode:
                age = 2 * T - x
                rate *= 1 - share * np.exp(-ratio * omega * age) * (
                    np.cos(omega * age) + ratio * np.sin(omega * age)
                )
            result += wt @ rate
        return float(result)

    cuts = sorted(
        {
            0.0,
            2 * T,
            *(i * T / 16 for i in range(1, 32)),
            T - gap,
            T + gap,
            *(T + s * 1e-6 for s in (-50, -20, -12, -8, -4, 4, 8, 12, 20, 50)),
        }
    )
    readings = []
    for cut in cuts:
        exact = integrate(cut)
        readings.append(
            dict(
                time_s=cut,
                direct_rad=exact,
                corrected_error_rad=phase_memory.delayed_phase(fixed, step, 2 * T - cut)
                - exact,
                previous_error_rad=phase_memory.delayed_phase(legacy, step, 2 * T - cut)
                - exact,
            )
        )
    direct_mode = integrate(2 * T, mode=True)
    modes = {
        key: float(return_validation.forecasts(data, step, period, ratio, share))
        for key, data in (("corrected", fixed), ("previous", legacy))
    }
    prompt_direct = action.phase(setup, panels=8, time_panels=32)
    return dict(
        half_middle_gap_us=half_gap_us,
        resolution=resolution,
        panels_per_half=nt,
        observed_rad=analyse.MEASURED,
        observed_se=analyse.STAT_ERROR,
        published_reference_rad=analyse.published_transfer()[0],
        prompt_rad=float(fixed[-1]),
        independent_prompt_rad=prompt_direct,
        independent_prompt_difference_rad=fixed[-1] - prompt_direct,
        corrected_max_error_rad=max(abs(r["corrected_error_rad"]) for r in readings),
        previous_max_error_rad=max(abs(r["previous_error_rad"]) for r in readings),
        frozen_mode=dict(
            period_s=period,
            gamma_over_omega=ratio,
            delayed_share=share,
            direct_rad=direct_mode,
            **modes
        ),
        numerical_bounds=bounds,
        reads=readings,
    )
