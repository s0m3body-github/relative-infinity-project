"""Transport both paths through resolved Bragg kicks and replay the nine tungsten runs."""

from functools import cache
from math import ceil, hypot

import numpy as np
from numpy.polynomial import chebyshev as cheb

from .. import phase, records
from . import bragg_exchange as b, phase_oscillator, return_phases


@cache
def axis_table():
    order, width, left, count = 12, 0.02, -8.0, 440
    theta = (np.arange(order) + 0.5) * np.pi / order
    nodes = left + width * (np.arange(count)[:, None] + (1 + np.cos(theta)) / 2)
    transform = 2 / order * np.cos(np.arange(order)[:, None] * theta)
    transform[0] /= 2
    coeff = np.array(
        [
            func(nodes) @ transform.T
            for func in (
                return_phases.axis_potential,
                phase_oscillator.radial_gradient,
                phase_oscillator.vertical_gradient,
            )
        ]
    )

    def kernel(z):
        u = (z - left) / width
        idx = np.floor(u).astype(int)
        if idx.min() < 0 or idx.max() >= count:
            raise ValueError("A path left the axial source table.")
        return np.array(
            [cheb.chebval(2 * (u - idx) - 1, c[idx].T, tensor=False) for c in coeff]
        )

    return kernel


def recoil_paths(order, spacing):
    events = np.array(b.sequence(order, spacing))
    times = events[:, 0]
    momentum = np.vstack((np.zeros(2), np.cumsum(events[:, 1:], axis=0)))
    moment = np.vstack((np.zeros(2), np.cumsum(times[:, None] * events[:, 1:], axis=0)))

    def positions(t):
        idx = np.searchsorted(times, t, side="right")
        return phase.RECOIL * (t[:, None] * momentum[idx] - moment[idx])

    return times, momentum, positions


def flight(spacing, panels):
    times, momentum, wide = recoil_paths(52, spacing)
    _, _, narrow = recoil_paths(4, spacing)
    edges = np.unique(times)
    tv = phase.T + phase.APEX_DELAY
    vmax_times = np.clip(
        tv
        + phase.RECOIL
        * (momentum[np.searchsorted(times, edges[:-1], side="right"), 0] - 26)
        / phase.GRAVITY,
        edges[:-1],
        edges[1:],
    )

    def broad(t):
        free = -phase.GRAVITY * (t - tv) ** 2 / 2 - 26 * phase.RECOIL * t
        return (free[:, None] + wide(t)).T

    maximum = max(broad(np.r_[edges, vmax_times])[0])
    nodes = [
        phase.gauss4(l, r, max(1, ceil((r - l) * panels / phase.T)))
        for l, r in zip(edges, edges[1:])
    ]
    t, w = np.concatenate(nodes).T
    top, bottom = broad(t) - maximum
    up, down = narrow(t).T
    half = (up - down) / 2
    arms = np.array(
        [[top, bottom], [top + half, top - half], [bottom + half, bottom - half]]
    )
    return arms, w, float(np.diff(wide(np.array([phase.T])), axis=1)[0, 0] * -1)


@cache
def measured():
    rows = records.calibrated_settings()
    return sorted({r["height"] for r in rows}), rows


def values(geometry, baseline, kernel=None):
    arms, w, _ = geometry
    heights, _ = measured()
    paths = arms[None, :, :, :] + np.array(heights)[:, None, None, None]
    source = axis_table() if kernel is None else kernel
    factor = -return_phases.MASS_PHASE * np.array([1, 13, 13])
    # The kernel can also return the two source-position derivatives.
    sample = (source(paths.ravel()) - source((paths - baseline).ravel())).reshape(
        -1, *paths.shape
    )
    triple = ((sample[:, :, :, 0, :] - sample[:, :, :, 1, :]) @ w) * factor
    return np.concatenate(
        (
            triple,
            (triple[:, :, 0] - (triple[:, :, 1] + triple[:, :, 2]) / 2)[:, :, None],
        ),
        axis=2,
    ).reshape(len(sample), -1)


def scores(value):
    _, rows = measured()
    y = np.array([r["observed"] for r in rows])
    se = np.array([r["se"] for r in rows])
    stat = (value[0] - y) / se
    position = records.POSITION_SE * np.hypot(value[1], value[2])
    return stat, (value[0] - y) / np.hypot(position, se), position


def start(clock):
    return {
        "pre-brake": 0.24,
        "drift": 110 * phase.RECOIL * 0.380,
        "at-splitter": 0.24,
    }[clock]


def separation(clock, pair_ms):
    if clock == "at-splitter":
        return 0.24
    dt = pair_ms * 0.001
    centres = [(i + 0.5) * dt for i in range(27)]
    return b.braking(start(clock), 27 * dt, centres, centres)[0]


def study(clock, kick_us, resolution):
    nt = {"coarse": 96, "fine": 192}[resolution]
    geometry = flight(kick_us * 1e-6, nt)
    _, rows = measured()
    ref = np.array(
        [
            (r["reference"] - r["observed"])
            / hypot(r["reference_position_se"], r["se"])
            for r in rows
        ]
    )
    selected = abs(ref) <= 2

    def entry(dt):
        base = separation(clock, dt)
        val = values(geometry, base)
        stat, z, pos = scores(val)
        return dict(
            pair_ms=dt,
            splitter_separation_m=base,
            pointwise_pass=int(sum(abs(z) <= 2)),
            reference_pass=int(sum(selected & (abs(z) <= 2))),
            worst_reference_pull=max(abs(z[selected])),
            phases=val[0].tolist(),
            position_se=pos.tolist(),
            pulls=z.tolist(),
            stat_pulls=stat.tolist(),
        )

    settings = [0] if clock == "at-splitter" else np.arange(0.0, 6.0001, 0.1)
    points = [entry(dt) for dt in settings]
    windows = []
    for left, right in zip(points, points[1:]):
        if (left["worst_reference_pull"] <= 2) == (right["worst_reference_pull"] <= 2):
            continue
        lo, hi = left["pair_ms"], right["pair_ms"]
        before = left["worst_reference_pull"] <= 2
        for _ in range(22):
            mid = (lo + hi) / 2
            if (entry(mid)["worst_reference_pull"] <= 2) == before:
                lo = mid
            else:
                hi = mid
        windows.append(
            dict(
                pair_ms_bracket=[lo, hi],
                separation_m=separation(clock, (lo + hi) / 2),
                enters=not before,
            )
        )
    examples = [p for p in points if abs(p["pair_ms"] - round(p["pair_ms"])) < 1e-8]
    if resolution == "fine":

        def exact(z):
            return np.array(
                [
                    f(z)
                    for f in (
                        return_phases.axis_potential,
                        phase_oscillator.radial_gradient,
                        phase_oscillator.vertical_gradient,
                    )
                ]
            )

        direct = values(
            flight(kick_us * 1e-6, nt * 2), examples[0]["splitter_separation_m"], exact
        )
        delta = max(abs(direct[0] - examples[0]["phases"]))
        if delta > 1e-6:
            raise ArithmeticError("Direct and interpolated source phases differ.")
    else:
        delta = None
    if kick_us == 0 and clock != "drift":
        if (
            max(
                abs(p - r["local"])
                for p, r in zip(points[0]["phases"], rows, strict=True)
            )
            > 1e-6
        ):
            raise ArithmeticError(
                "The zero-duration paths fail the archived scalar control."
            )
    return dict(
        clock=clock,
        kick_spacing_us=kick_us,
        resolution=resolution,
        numerical_panels=nt,
        wide_separation_at_mirror_m=geometry[2],
        reference_count=int(sum(selected)),
        crossings=windows,
        examples=examples,
        minimax_sample=min(points, key=lambda p: p["worst_reference_pull"]),
        scanned_pairs=len(points),
        phase_direct_refinement_max_rad=delta,
        observations=[
            dict(
                height=r["height"],
                channel=r["channel"],
                observed=r["observed"],
                se=r["se"],
                reference=r["reference"],
                published_band=r["trace"],
                reference_pull=z,
            )
            for r, z in zip(rows, ref, strict=True)
        ],
        runs=[
            r._asdict() | dict(beyond=phase.reductions([r])[0])
            for r in phase.readings()
        ],
    )
