"""Fit a causal oscillatory phase mode in two readings and reserve the other heights."""

from math import hypot, pi, sqrt

import numpy as np

from gravity.tungsten_phase import analyse, apparatus
from .. import phase, records
from . import phase_memory as memory
from . import return_phases as trace


def radial_gradient(z):
    angle = 85 * pi / 180
    mass = (phase.OUTER**2 - phase.INNER**2) * phase.HEIGHT
    terms = (
        wr * wy * r * r / (r * r + (z - y) ** 2) ** 1.5
        for r, wr in phase.gauss4(phase.INNER, phase.OUTER, 2)
        for y, wy in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, 4)
    )
    return 2 * np.sin(angle) / angle / mass * sum(terms)


def vertical_gradient(z):
    result = np.zeros_like(z)
    for y, wy in phase.gauss4(-phase.HEIGHT / 2, phase.HEIGHT / 2, 4):
        x = z - y
        ri, ro = np.hypot(phase.INNER, x), np.hypot(phase.OUTER, x)
        result -= 2 * wy / phase.HEIGHT * x / ((ri + ro) * ri * ro)
    return result


def oscillating_weights(n, step, ratio, half_period):
    q = (ratio - 1j) * pi / half_period
    mean_decay = -np.expm1(-q * step) / (q * step)
    z = 1.0 - mean_decay * np.exp(-q * step * np.arange(n - 1, -1, -1))
    return z.real + ratio * z.imag


def band(intercept, slope, width):
    if slope == 0:
        return (0.0, 1.0) if abs(intercept) <= width else (1.0, 0.0)
    lo, hi = sorted(((-width - intercept) / slope, (width - intercept) / slope))
    return max(0.0, lo), min(1.0, hi)


def sweep(resolution, damping):
    ratio = int(damping) / 1000
    nt, _, nft, disk = trace.MESHES[resolution]
    sizes = 129 if resolution == "coarse" else 1025
    rows = records.calibrated_settings()
    keys = [(r["height"], r["channel"]) for r in rows]
    train = keys.index((trace.HEIGHT, "upper"))
    upper = keys.index((0.089483193, "upper"))
    wide = keys.index((-0.002758772, "wide"))
    y = np.array([r["observed"] for r in rows])
    se = np.array([r["se"] for r in rows])
    standard = np.array(
        [
            (r["reference"] - r["observed"])
            / hypot(r["reference_position_se"], r["se"])
            for r in rows
        ]
    )
    in_reference = abs(standard) <= 2
    base = []
    for potential in (trace.axis_potential, radial_gradient, vertical_gradient):
        data = trace.stanford_traces(nt, potential)
        base.append([data[k] for k in keys])
    base = np.array(base)
    base[1:] *= records.POSITION_SE
    prompt = base[:, :, -1]
    increments = np.diff(base, axis=2).reshape(-1, 2 * nt)
    if (
        max(
            abs(
                np.hypot(*prompt[1:]) - np.array([r["local_position_se"] for r in rows])
            )
        )
        > 0.00001
    ):
        raise ArithmeticError(
            "Instantaneous position sensitivity disagrees with archive."
        )
    flo, _ = trace.florence_trace(apparatus.NOMINAL, nft, disk)
    fdelta = np.diff(flo)
    f0, fse = analyse.published_transfer()
    strength = (f0 - 0.000007) / flo[-1]
    yf = analyse.MEASURED
    half_periods = np.geomspace(0.015, 1.64, sizes)
    si = phase.T / nt
    sf = apparatus.NOMINAL.pulse_spacing / nft

    def endpoints(period):
        sw = oscillating_weights(2 * nt, si, ratio, period)
        fw = oscillating_weights(2 * nft, sf, ratio, period)
        return (increments @ sw).reshape(prompt.shape), 0.000007 + strength * (
            fdelta @ fw
        )

    def training_root(s1, f1):
        ds = s1[0, train] - prompt[0, train]
        if ds == 0:
            return None
        b = (y[train] - prompt[0, train]) / ds
        return f0 + b * (f1 - f0) - yf if 0 <= b <= 1 else None

    best = None
    passing = eligible = reference_shapes = 0
    previous = None
    roots = []
    rows_passing = []
    reference_witnesses = []

    def assess(period, s1, f1):
        nonlocal best, passing, eligible, reference_shapes
        diff = s1 - prompt
        f = np.array([(f0 - yf) / fse, (prompt[0, train] - y[train]) / se[train]])
        g = np.array([(f1 - f0) / fse, diff[0, train] / se[train]])
        b = float(np.clip(-f @ g / (g @ g), 0, 1)) if g @ g else 0.0
        score = float((f + b * g) @ (f + b * g))
        fl, fh = band(f[0], g[0], 2.0)
        sl, sh = band(f[1], g[1], 2.0)
        lo, hi = max(fl, sl), min(fh, sh)
        if lo <= hi:
            eligible += 1
        if fl <= fh:
            # A change in the pass/fail count can only occur at a real root
            # of the published two-error pointwise inequality.
            z = prompt[0] - y
            c0 = z * z - 4 * (se**2 + (prompt[1:] ** 2).sum(axis=0))
            c1 = 2 * z * diff[0] - 8 * (prompt[1:] * diff[1:]).sum(axis=0)
            c2 = diff[0] ** 2 - 4 * (diff[1:] ** 2).sum(axis=0)
            cuts = {fl, fh}
            if lo <= hi:
                cuts.update((lo, hi))
            seen = set()
            for i in [upper, *np.flatnonzero(in_reference)]:
                if i in seen:
                    continue
                seen.add(i)
                u = float(np.clip(-c1[i] / (2 * c2[i]), fl, fh)) if c2[i] > 0 else fl
                if min(c0[i] + v * (c1[i] + v * c2[i]) for v in (fl, fh, u)) > 1e-14:
                    cuts.clear()
                    break
                for root in np.polynomial.polynomial.polyroots((c0[i], c1[i], c2[i])):
                    if abs(root.imag) < 1e-12 and fl < root.real < fh:
                        cuts.add(float(root.real))
            cuts = sorted(cuts)
            shares = [(l + r) / 2 for l, r in zip(cuts, cuts[1:])] + cuts
            found = False
            for share in shares:
                v = prompt + share * diff
                zhold = (v[0] - y) / np.sqrt(se * se + (v[1:] ** 2).sum(axis=0))
                if max(abs(zhold[in_reference])) <= 2 + 1e-10:
                    witness = dict(
                        half_period_s=period,
                        share=share,
                        max_reference_pull=max(abs(zhold[in_reference])),
                        upper_431_nominal_stat_pull=(v[0, train] - y[train])
                        / se[train],
                        upper_431_pointwise_pull=zhold[train],
                        upper_895_pull=zhold[upper],
                        wide_control_pull=zhold[wide],
                        florence_rad=f0 + share * (f1 - f0),
                    )
                    if not found:
                        reference_shapes += 1
                        reference_witnesses.append(witness)
                        found = True
                    if lo <= share <= hi:
                        passing += 1
                        rows_passing.append(witness)
                        break
        if (
            best is None
            or score < best["training_chi2"] - 1e-12
            or (
                abs(score - best["training_chi2"]) <= 1e-12
                and period < best["half_period_s"]
            )
        ):
            value = prompt + b * diff
            pulls = (value[0] - y) / np.sqrt(se * se + (value[1:] ** 2).sum(axis=0))
            best = dict(
                half_period_s=period,
                returned_share=b,
                negative_weight=b * memory.negative_weight(ratio, 1.0),
                training_chi2=score,
                training_pulls=(f + b * g).tolist(),
                florence_rad=f0 + b * (f1 - f0),
                original_pointwise_passes=int(sum(abs(pulls) <= 2)),
                reference_passing_components=int(sum(in_reference)),
                matched_reference_components=int(sum(in_reference & (abs(pulls) <= 2))),
                upper_895_pull=pulls[upper],
                wide_control_pull=pulls[wide],
                readings=[
                    dict(
                        height_m=k[0],
                        channel=k[1],
                        observed_rad=r["observed"],
                        prediction_rad=v,
                        position_se_rad=e,
                        pull=z,
                        standard_pull=ref,
                    )
                    for k, r, v, e, z, ref in zip(
                        keys,
                        rows,
                        value[0],
                        np.hypot(*value[1:]),
                        pulls,
                        standard,
                        strict=True,
                    )
                ],
            )

    for period in half_periods:
        s1, f1 = endpoints(period)
        assess(period, s1, f1)
        residual = training_root(s1, f1)
        if residual is not None and previous is not None and residual * previous[1] < 0:
            left, other = previous
            right = period
            for _ in range(32):
                mid = (left + right) / 2
                s2, f2 = endpoints(mid)
                value = training_root(s2, f2)
                if value is None:
                    break
                if other * value <= 0:
                    right = mid
                else:
                    left, other = mid, value
            else:
                share = (y[train] - prompt[0, train]) / (
                    s2[0, train] - prompt[0, train]
                )
                v = prompt + share * (s2 - prompt)
                held = (v[0] - y) / np.sqrt(se * se + (v[1:] ** 2).sum(axis=0))
                roots.append(
                    dict(
                        half_period_s=mid,
                        returned_share=share,
                        upper_895_pull=held[upper],
                        wide_control_pull=held[wide],
                        max_reference_pull=max(abs(held[in_reference])),
                    )
                )
                assess(mid, s2, f2)
        previous = (period, residual) if residual is not None else None
    # Independent recursive integration of the best pure mode checks the panel convention.
    half = best["half_period_s"]
    s1, f1 = endpoints(half)
    expected = memory.oscillator_phase(base[0, train], si, ratio * pi / half, pi / half)
    if abs(expected - s1[0, train]) > 1e-8:
        raise ArithmeticError(
            "Time convolution disagrees with the independent oscillator recurrence."
        )
    return dict(
        resolution=resolution,
        damping_ratio=ratio,
        half_period_range_s=[0.015, 1.64],
        sampled_periods=sizes,
        centre_calibration_roots=roots,
        shapes_with_allowed_training_share=eligible,
        shapes_with_florence_and_reference_only=reference_shapes,
        example_reference_only_witnesses=reference_witnesses[:4],
        shapes_with_all_reference_controls=passing,
        example_joint_witnesses=rows_passing[:4],
        training_selected=best,
    )
