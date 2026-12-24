"""Time-resolved source phases on the published Stanford and Florence trajectories."""

from dataclasses import replace
from math import factorial, pi, sin, sqrt

import numpy as np
from numpy.polynomial import chebyshev

from gravity.tungsten_phase import action, analyse
from gravity.tungsten_phase import apparatus as a
from .. import phase, placement, records
from . import phase_memory as memory


HEIGHT = 0.043118634
MASS_PHASE = phase.RECOIL_MASS * phase.G * phase.MASS / phase.HBAR
ARITHMETIC = 0.00001
MESHES = {"coarse": (1024, 2, 2048, 128), "fine": (2048, 4, 8192, 192)}
SETUPS = {
    "nominal": a.NOMINAL,
    "apex-plus-mm": replace(a.NOMINAL, apex_offset=0.001),
    "spacing-plus-mm": replace(a.NOMINAL, cloud_separation=0.329),
    "apex-later-ms": replace(a.NOMINAL, apex_delay=0.007),
}


def prefix(terms):
    """The weights already include seconds. Always end on whole Gauss panels."""
    panels = np.asarray(terms).reshape(-1, 4).sum(axis=1)
    return np.r_[0.0, np.cumsum(panels)]


def axis_potential(z):
    return sum(
        (2 * w / phase.HEIGHT)
        / (np.hypot(phase.INNER, z - y) + np.hypot(phase.OUTER, z - y))
        for y, w in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, 4)
    )


def stanford_traces(nt, kernel=axis_potential):
    traces = {}
    for h in sorted({run.height for run in phase.readings()}):
        w, split, centre, baseline = np.array(list(phase.time_samples(h, nt))).T
        for name, shift, scale in (("wide", 0, 1), ("upper", 1, 13), ("lower", -1, 13)):
            za = centre + shift * split + split / scale
            zb = centre + shift * split - split / scale
            terms = (kernel(za) - kernel(zb)) - (
                kernel(za - baseline) - kernel(zb - baseline)
            )
            traces[h, name] = prefix(-w * scale * MASS_PHASE * terms)
        traces[h, "beyond"] = (
            traces[h, "wide"] - (traces[h, "upper"] + traces[h, "lower"]) / 2
        )
    return traces


def placement_prefixes(nt, spatial, height, channel, samples=None):
    """Signed degree-three placement coefficients at every prefix up to recombination."""
    d = records.POSITION_SE
    scale, shift = {"upper": (13, 1), "wide": (1, 0)}[channel]
    if samples is None:
        w, split, middle, base = np.array(list(phase.time_samples(height, nt))).T
        za = middle + shift * split + split / scale
        zb = middle + shift * split - split / scale
    else:
        w, za, zb, base = samples
    coeff = np.zeros((len(placement.POWERS), len(w)))
    angle = 85 * pi / 180
    c1 = sin(angle) / angle
    c2 = 0.5 + sin(2 * angle) / (4 * angle)
    c3 = (3 * sin(angle) + sin(3 * angle) / 3) / (4 * angle)
    for r, wr in phase.gauss4(phase.INNER, phase.OUTER, spatial):
        for y, wy in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, spatial):
            ws = 2 * r * wr * wy / ((phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT)
            for z, sign in ((za, 1), (zb, -1), (za - base, -1), (zb - base, 1)):
                inv = 1 / (r * r + (y - z) ** 2)
                x, b, q = d * r * inv, d * (y - z) * inv, d * d * inv
                terms = (
                    1,
                    x * c1,
                    b,
                    (3 * x * x * c2 - q) / 2,
                    (3 * x * x * (1 - c2) - q) / 2,
                    (3 * b * b - q) / 2,
                    3 * x * b * c1,
                    (5 * x**3 * c3 - 3 * q * x * c1) / 2,
                    15 * x**3 * (c1 - c3) / 2,
                    (15 * x * x * b * c2 - 3 * q * b) / 2,
                    (15 * x * x * b * (1 - c2) - 3 * q * b) / 2,
                    (15 * x * b * b * c1 - 3 * q * x * c1) / 2,
                    (5 * b**3 - 3 * q * b) / 2,
                )
                weight = -scale * MASS_PHASE * sign * w * ws * np.sqrt(inv)
                for i, term in enumerate(terms):
                    coeff[i] += weight * term
    co = np.array([prefix(row) for row in coeff])
    abs_w = 4 * 2 * phase.T * scale * MASS_PHASE
    b = phase.INNER - d
    radius = b / 2
    q = d / phase.INNER
    tail = abs_w / phase.INNER * q**4 / (1 - q)
    coeff4 = factorial(4) ** 4 / (9 * factorial(8) ** 2)
    vmax = phase.GRAVITY * (phase.T + abs(phase.APEX_DELAY)) + 30 * phase.RECOIL
    assert 0.003 * (vmax + 0.003 * phase.GRAVITY / 2) < radius
    gauss = (
        abs_w
        / radius
        * coeff4
        * (
            (phase.T / nt / 0.003) ** 8
            + (phase.HEIGHT / spatial / radius) ** 8
            + 2
            * (phase.OUTER + radius)
            / (phase.OUTER + phase.INNER)
            * ((phase.OUTER - phase.INNER) / spatial / radius) ** 8
        )
    )
    # |A''| <= sum |GmM/hbar| v/b². The middle pulse is itself a knot.
    interpolation = 4 * scale * MASS_PHASE * vmax / b**2 * (phase.T / nt) ** 2 / 8
    return co, dict(
        series_error_rad=tail,
        quadrature_bound_rad=gauss,
        interpolation_bound_rad=interpolation,
        assumed_arithmetic_rad=ARITHMETIC,
    )


def cut_masks(nt):
    delays = np.linspace(2 * phase.T, 0.0, 2 * nt + 1)
    cut = 2 * a.NOMINAL.pulse_spacing
    return delays <= cut + phase.T / nt, delays >= cut - phase.T / nt


def ball_span(co):
    return np.hypot(co[1], co[2]) + abs(co[3:]).sum(axis=0)


def stanford_ball(nt, spatial):
    co, errors = placement_prefixes(nt, spatial, HEIGHT, "upper")
    span = ball_span(co) + sum(errors.values())
    lower, upper = co[0] - span, co[0] + span
    near, far = cut_masks(nt)
    return dict(
        prompt_interval_rad=[lower[-1], upper[-1]],
        before_cut_min_rad=min(lower[near]),
        after_cut_min_rad=min(0.0, min(lower[far])),
        cut_s=2 * a.NOMINAL.pulse_spacing,
        **errors
    )


def florence_table(setup, disk):
    # Interpolate the archived finite-source potential along the vertical axis.
    order, width, left, count = 12, 0.02, -0.8, 75
    theta = pi * (np.arange(order) + 0.5) / order
    nodes = left + width * (np.arange(count)[:, None] + (1 + np.cos(theta)) / 2)
    values = np.array(
        [sum(action.layer_potential(z, setup, disk)) for z in nodes.ravel()]
    )
    transform = 2.0 / order * np.cos(np.arange(order)[:, None] * theta)
    transform[0] /= 2.0
    coeff = values.reshape(nodes.shape) @ transform.T

    def potential(z):
        cell = (z - left) / width
        idx = np.floor(cell).astype(int)
        if min(idx) < 0 or max(idx) >= count:
            raise ValueError("Atom trajectory outside the potential table.")
        return chebyshev.chebval(2 * (cell - idx) - 1, coeff[idx].T, tensor=False)

    # A Chebyshev cardinal sum is <= 2*order by the cosine transform.
    clearance, mass = 0.047, 600.0
    table_error = (
        8
        * 2
        * setup.pulse_spacing
        * a.G
        * a.RECOIL_MASS
        / a.HBAR
        * (2 * mass / clearance * (width / (4 * clearance)) ** order)
    )
    return potential, table_error, 2 * order


def florence_rate(setup, t, potential):
    T = setup.pulse_spacing
    recoil = a.HBAR * a.K / a.RECOIL_MASS
    rate = np.zeros_like(t)
    for heights, cfg in ((setup.close, 1), (setup.far, -1)):
        for apex, cloud in (
            (setup.apex_offset, 1),
            (setup.apex_offset + setup.cloud_separation, -1),
        ):
            z = apex - setup.earth_g * (t - T - setup.apex_delay) ** 2 / 2
            for direction in (-1, 1):
                v = direction * recoil
                for centre in heights:
                    u = potential(z + v * np.minimum(t, T) - centre)
                    v2 = potential(z + v * np.maximum(0.0, t - T) - centre)
                    rate += cfg * cloud * direction * (u - v2) / 2
    return (a.G * a.RECOIL_MASS / a.HBAR) * rate


def florence_trace(setup, nt, disk, table=None):
    potential, table_error, lebesgue = (
        florence_table(setup, disk) if table is None else table
    )
    t, w = np.array(a.prefix_times(setup, nt)).T
    trace = prefix(w * florence_rate(setup, t, potential))
    T = setup.pulse_spacing
    recoil = a.HBAR * a.K / a.RECOIL_MASS
    time_error, disk_error = analyse.truncation_bound(disk, nt)
    quadrature = float(time_error + lebesgue * disk_error) + table_error
    vmax = setup.earth_g * (T + abs(setup.apex_delay)) + recoil
    interpolation = (
        8 * (a.G * a.RECOIL_MASS / a.HBAR) * 600 * vmax / 0.047**2 * (T / nt) ** 2 / 8
    )
    if setup.half_middle_gap:
        # A truncated panel contains a jump in A'. Its linear interpolation error
        # adds at most h*f*(1-f)*|jump| at fractional position f within the panel.
        edges = T + np.array([-setup.half_middle_gap, setup.half_middle_gap])
        h = T / nt
        f = (edges / h) % 1.0
        rate_error = (float(lebesgue * disk_error) + table_error) / (
            2 * T
        ) + ARITHMETIC / (2 * T)
        interpolation += max(
            h * f * (1 - f) * (abs(florence_rate(setup, edges, potential)) + rate_error)
        )
    error = quadrature + interpolation + ARITHMETIC
    return trace, dict(
        maximum_rad=float(max(trace)) + error,
        minimum_rad=float(min(trace)) - error,
        maximum_at_delay_s=(len(trace) - 1 - int(np.argmax(trace))) * T / nt,
        quadrature_and_table_bound_rad=quadrature,
        interpolation_bound_rad=interpolation,
        assumed_arithmetic_rad=ARITHMETIC,
    )


def transfer(ball, florence_bound, prompt, nominal_anchor, observation, se):
    published, combined_se = analyse.published_transfer()
    bias = 0.000007
    endpoint_error = florence_bound["quadrature_and_table_bound_rad"] + ARITHMETIC
    # Lower endpoint for raw response after transferring the published prompt gain.
    low = (
        (analyse.MEASURED - 2 * combined_se - bias)
        * (nominal_anchor - endpoint_error)
        / (published - bias)
    )
    max_f = florence_bound["maximum_rad"]
    late = memory.late_fraction_bound(max_f, low) if low <= max_f else None
    early, far = ball["before_cut_min_rad"], ball["after_cut_min_rad"]
    ceiling = observation + 2 * se
    required = (
        max(0.0, (early - ceiling) / (early - far))
        if early > far
        else float(early > ceiling)
    )
    return dict(
        florence_raw_lower_required_rad=low,
        calibrated_late_fraction_max=late,
        stanford_observed_rad=observation,
        stanford_se_rad=se,
        stanford_ceiling_rad=ceiling,
        stanford_minimum_with_florence_rad=(
            memory.lower_with_late_fraction(early, far, late)
            if late is not None
            else None
        ),
        stanford_late_fraction_required=required,
        florence_maximum_if_stanford_passes_rad=max_f * (1 - required),
        required_florence_upward_correction_rad=analyse.MEASURED
        - 2 * analyse.STAT_ERROR
        - max_f * (1 - required),
        published_florence_rad=published,
        published_florence_combined_se=combined_se,
        setup_florence_rad=prompt,
        nominal_florence_anchor_rad=nominal_anchor,
        assumed_prompt_transfer_gain=(published - bias) / nominal_anchor,
    )


def experiment(resolution, configuration):
    nt, nr, nft, disk = MESHES[resolution]
    traces = stanford_traces(nt)
    ball = stanford_ball(nt, nr)
    setup = SETUPS[configuration]
    flo, fb = florence_trace(setup, nft, disk)
    rows = records.calibrated_settings()
    reserved = next(r for r in rows if (r["height"], r["channel"]) == (HEIGHT, "upper"))
    nominal_anchor = (
        flo[-1] if configuration == "nominal" else action.phase(a.NOMINAL, panels=8)
    )
    joint = transfer(
        ball, fb, flo[-1], nominal_anchor, reserved["observed"], reserved["se"]
    )
    controls = []
    for r in rows:
        key = r["height"], r["channel"]
        controls.append(
            dict(
                height_m=key[0],
                channel=key[1],
                observation_rad=r["observed"],
                statistical_se_rad=r["se"],
                published_band_rad=r["trace"],
                prompt_rad=traces[key][-1],
                archived_prompt_rad=r["local"],
            )
        )
    runs = []
    for run in phase.readings():
        (grouped,) = phase.reductions([run])
        runs.append(
            dict(
                height_m=run.height,
                run=run.number,
                beyond_rad=grouped["beyond"],
                beyond_se_rad=grouped["beyond_error"],
            )
        )
    alternatives = []
    for tau in (0.0, 0.01, 0.04, 0.08, 0.16, 0.32, 0.64, 1.28):
        f = memory.exponential_phase(flo, setup.pulse_spacing / nft, tau)
        forecasts = [
            memory.exponential_phase(
                traces[r["height"], r["channel"]], phase.T / nt, tau
            )
            for r in rows
        ]
        alternatives.append(
            dict(
                tau_s=tau,
                stanford_rad=forecasts,
                florence_nominal_rad=f,
                florence_with_prompt_gain_rad=0.000007
                + joint["assumed_prompt_transfer_gain"] * f,
            )
        )
    if max(abs(r["prompt_rad"] - r["archived_prompt_rad"]) for r in controls) > 1e-6:
        raise ArithmeticError(
            "Instantaneous Stanford phases disagree with the independent replay."
        )
    direct = action.phase(setup, panels=8)
    if abs(flo[-1] - direct) > 1e-7:
        raise ArithmeticError(
            "Instantaneous Florence phase disagrees with direct source integration."
        )
    return dict(
        resolution=resolution,
        configuration=configuration,
        mesh=[nt, nr, nft, disk],
        stanford_ball=ball,
        florence_bound=fb,
        transfer=joint,
        stanford=controls,
        runs=runs,
        exponential_responses=alternatives,
        florence_direct_prompt_rad=direct,
    )
