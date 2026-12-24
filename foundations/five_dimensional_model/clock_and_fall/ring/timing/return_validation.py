"""Transfer frozen Stanford/two-cloud responses to the three-cloud detector."""

import csv
from dataclasses import replace
from itertools import combinations
from math import cos, exp, factorial, pi, sin

import numpy as np

from gravity.tungsten_phase import analyse, apparatus as a
from gravity.tungsten_phase.curvature import gravity, source
from .. import phase, placement, records
from . import phase_memory as memory
from . import phase_oscillator as oscillator
from . import return_phases as trace


def curvature_trace(nt, disk, spacing=None):
    field, pulses = gravity.published_inputs()
    if spacing is not None:
        if not 0 < spacing <= pulses.period:
            raise ValueError(
                "The published quadrature bound covers this flight up to 160 ms."
            )
        pulses = replace(pulses, period=spacing)
    training = source.training_fields(field)
    h1, h2, _, _ = source.fit_layers(training)
    potential, table_error, leb = trace.florence_table(a.NOMINAL, disk)
    t, w = np.array(
        a.gauss4(0.0, pulses.period, nt)
        + a.gauss4(pulses.period, 2 * pulses.period, nt)
    ).T
    cloud = []
    for i in range(3):
        apex = pulses.lower_apex + i * pulses.spacing
        z = (
            apex
            - pulses.fall_g * (t - pulses.period - pulses.apex_after_middle) ** 2 / 2
        )
        rate = np.zeros_like(t)
        for direction in (-1, 1):
            v = direction * gravity.RECOIL_SPEED
            for h in (h1, h2):
                rate += (
                    direction
                    / 2
                    * (
                        potential(z + v * np.minimum(t, pulses.period) - h)
                        - potential(z + v * np.maximum(0.0, t - pulses.period) - h)
                    )
                )
        cloud.append(trace.prefix(-w * a.G * a.RECOIL_MASS / a.HBAR * rate))
    result = memory.curvature_contrast(cloud)
    pair = source.source_adjacent((h1, h2), pulses, "potential", panels=8)
    if abs(result[-1] - (pair[1] - pair[0])) > 1e-7:
        raise ArithmeticError(
            "Three-cloud prompt limit disagrees with direct integration."
        )
    time_error, disk_error = analyse.truncation_bound(disk, nt)
    b = 0.047
    v = (
        pulses.fall_g * (pulses.period + abs(pulses.apex_after_middle))
        + gravity.RECOIL_SPEED
    )
    # Each arm pair differs by at most v_recoil*T in height and v_recoil in speed.
    # Four signed cloud weights and at most 600 kg in the two source layers.
    second = (
        4
        * a.G
        * a.RECOIL_MASS
        / a.HBAR
        * 600
        * gravity.RECOIL_SPEED
        * (1 / b**2 + 2 * v * pulses.period / b**3)
    )
    error = (
        float(time_error + leb * disk_error)
        + table_error
        + second * (pulses.period / nt) ** 2 / 8
        + trace.ARITHMETIC
    )
    with (gravity.DATA / "reported.csv").open(newline="") as stream:
        archive = {r["observable"]: r for r in csv.DictReader(stream)}
    row = archive["upper_gradient_phase_minus_lower"]
    calibration = dict(
        layer_heights_m=[h1, h2],
        calibration_points=len(training),
        lower_apex_m=pulses.lower_apex,
        pulse_spacing_s=pulses.period,
        nominal_prompt_rad=result[-1],
        prefix_error_rad=error,
    )
    if spacing is None:
        calibration.update(
            observed_rad=float(row["value"]),
            se_rad=float(row["quoted_error"]),
            published_apparatus_rad=float(archive["collaboration_simulation"]["value"]),
        )
    else:
        pair = source.source_adjacent((h1, h2), pulses, "force", panels=6)
        calibration["ordinary_force_rad"] = pair[1] - pair[0]
    return result, calibration


def finite_gain(duration, period, ratio, share):
    """Total variation up to the physical read, including the instantaneous part."""
    w = pi / period

    def integral(t):
        return 1 - exp(-ratio * w * t) * (cos(w * t) + ratio * sin(w * t))

    edges = [i * period for i in range(int(duration / period) + 1)] + [duration]
    return (1 - share) + share * sum(
        abs(integral(r) - integral(l)) for l, r in zip(edges, edges[1:])
    )


def forecasts(data, step, period, ratio, share):
    weights = (1 - share) + share * oscillator.oscillating_weights(
        data.shape[-1] - 1, step, ratio, period
    )
    return np.diff(data, axis=-1) @ weights


def signed_pair_bound(co, errors, measured, stat):
    normalized = co / stat[:, None]
    normalized[:, 0] -= measured / stat
    best = -float("inf")
    for i, j in combinations(range(len(stat)), 2):
        for w in np.linspace(0.0, 1.0, 101):
            for sign in (-1, 1):
                p = w * normalized[i] + sign * (1 - w) * normalized[j]
                lower = (
                    abs(p[0])
                    - trace.ball_span(p)
                    - w * errors[i] / stat[i]
                    - (1 - w) * errors[j] / stat[j]
                )
                if lower > best:
                    best = lower
                    weights = [0.0] * len(stat)
                    weights[i], weights[j] = w, sign * (1 - w)
    return dict(minimum_largest_absolute_stat_pull=best, weights=weights)


def validate(packets, resolution):
    nt, nr, nft, disk = trace.MESHES[resolution]
    candidates = [("prompt", 1.0, 0.1, 0.0)]
    for params, files in sorted(packets, key=lambda p: p[0]["damping"]):
        s = files["rubidium-phase-oscillator.json"]
        if (
            params["resolution"] != "fine"
            or len(s["example_reference_only_witnesses"])
            != s["shapes_with_florence_and_reference_only"]
        ):
            raise ValueError(
                "Require every reference-passing example from the fine search."
            )
        for row in s["example_reference_only_witnesses"]:
            candidates.append(
                ("22 pointwise", row["half_period_s"], s["damping_ratio"], row["share"])
            )
        for row in s["centre_calibration_roots"]:
            candidates.append(
                (
                    "two training centres",
                    row["half_period_s"],
                    s["damping_ratio"],
                    row["returned_share"],
                )
            )
    data, cal = curvature_trace(nft, disk)
    scans = [curvature_trace(nft, disk, dt) for dt in (0.150, 0.155)]
    keys = [(trace.HEIGHT, "upper"), (0.089483193, "upper"), (-0.002758772, "wide")]
    rows = {(r["height"], r["channel"]): r for r in records.calibrated_settings()}
    measured = np.array([rows[k]["observed"] for k in keys])
    stat = np.array([rows[k]["se"] for k in keys])
    poly, errs = zip(*(trace.placement_prefixes(nt, nr, *k) for k in keys), strict=True)
    grid = np.arange(-40, 41) / 40
    points = np.array([(x, z) for x in grid for z in grid if x * x + z * z <= 1.0])
    monomials = np.array(
        [
            points[:, 0] ** i * points[:, 1] ** k * (j == 0)
            for i, j, k in placement.POWERS
        ]
    )
    from rip_queue.stanford_certificate import potential_table, DZ, NZ, ANGLE

    out = []
    for label, period, ratio, share in candidates:
        result = forecasts(data, cal["pulse_spacing_s"] / nft, period, ratio, share)
        total = finite_gain(2 * cal["pulse_spacing_s"], period, ratio, share)
        error = total * cal["prefix_error_rad"]
        gain_stan = finite_gain(2 * phase.T, period, ratio, share)
        co = forecasts(np.array(poly), phase.T / nt, period, ratio, share)
        # At a quadrature node the spatial series remainder is multiplied by
        # that panel's actual readout weight. All Gauss panels have equal duration.
        panel_weights = (1 - share) + share * oscillator.oscillating_weights(
            2 * nt, phase.T / nt, ratio, period
        )
        tail_multiplier = np.mean(abs(panel_weights))
        err = np.array(
            [
                e["series_error_rad"] * tail_multiplier
                + (sum(e.values()) - e["series_error_rad"]) * gain_stan
                for e in errs
            ]
        )
        ball = trace.ball_span(co[0]) + err[0]
        approx = co @ monomials
        best = np.argmin((abs(approx - measured[:, None]) / stat[:, None]).max(axis=0))
        x, z = points[best] * records.POSITION_SE
        tab = potential_table(float(x))
        direct = trace.stanford_traces(nt, lambda h: tab(h + z))
        actual = forecasts(
            np.array([direct[k] for k in keys]), phase.T / nt, period, ratio, share
        )
        # Exact source thickness in the independent off-axis lookup table. The
        # radius/angle quadratures precede Chebyshev interpolation in height.
        b = phase.INNER - records.POSITION_SE
        g4 = factorial(4) ** 4 / (9 * factorial(8) ** 2)
        assert 2 * phase.OUTER * abs(x) * (exp(0.35) - 1) < b * b / 2
        spatial = (
            g4
            * 2
            / b
            * (
                2
                * (phase.OUTER + b / 4)
                / (phase.INNER + phase.OUTER)
                * ((phase.OUTER - phase.INNER) / (b / 4)) ** 8
                + (2 * 85 * pi / 180 / ANGLE / 0.35) ** 8
            )
        )
        kernel = 2 / b * (DZ / (4 * b)) ** NZ + 2 * NZ * spatial
        abs_w = 4 * 2 * phase.T * trace.MASS_PHASE * np.array([13, 13, 1])
        h = phase.T / nt
        vmax = phase.GRAVITY * (phase.T + abs(phase.APEX_DELAY)) + 30 * phase.RECOIL
        direct_err = gain_stan * (
            abs_w
            * (
                kernel
                + g4 * 2 / b * (h / 0.003) ** 8
                + vmax / (2 * phase.T * b * b) * h * h / 8
            )
            + trace.ARITHMETIC
        )
        observed = cal["observed_rad"]
        # Carry an independent published prompt scale as a sensitivity at the same calibration.
        calibrated = result * cal["published_apparatus_rad"] / cal["nominal_prompt_rad"]
        timings = []
        for flight, meta in scans:
            dt = meta["pulse_spacing_s"]
            prediction = forecasts(flight, dt / nft, period, ratio, share)
            difference = prediction - result
            prompt_change = meta["nominal_prompt_rad"] - cal["nominal_prompt_rad"]
            timings.append(
                dict(
                    pulse_spacing_s=dt,
                    phase_rad=prediction,
                    minus_160ms_rad=difference,
                    excess_change_vs_prompt_rad=difference - prompt_change,
                    numerical_bound_on_phase_change_rad=error
                    + finite_gain(2 * dt, period, ratio, share)
                    * meta["prefix_error_rad"],
                    ordinary_force_rad=meta["ordinary_force_rad"],
                )
            )
        out.append(
            dict(
                selection=label,
                half_period_s=period,
                damping_ratio=ratio,
                returned_share=share,
                nominal_curvature_rad=result,
                nominal_minus_observed_rad=result - observed,
                numerical_allowance_rad=error,
                curvature_with_published_prompt_gain_rad=calibrated,
                bounded_431_rad=[co[0, 0] - ball, co[0, 0] + ball],
                two_reading_bound=signed_pair_bound(co, err, measured, stat),
                prospective_timings=timings,
                common_offset_xz_m=[x, z],
                shared_position_predictions_rad=actual.tolist(),
                shared_position_errors_rad=direct_err.tolist(),
                largest_shared_stat_pull=max(abs(actual - measured) / stat),
                largest_upper_enclosure_on_shared_pull=max(
                    (abs(actual - measured) + direct_err) / stat
                ),
            )
        )
    return dict(
        resolution=resolution,
        curvature=cal,
        held_out_readings=[
            dict(
                height_m=k[0],
                channel=k[1],
                observed_rad=rows[k]["observed"],
                se_rad=rows[k]["se"],
            )
            for k in keys
        ],
        forecasts=out,
    )
