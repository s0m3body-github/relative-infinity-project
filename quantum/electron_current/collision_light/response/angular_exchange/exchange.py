"""Coherent return to a direction supplied by the finite collision."""

from copy import deepcopy
from cmath import log as complex_log, sqrt as complex_sqrt
from functools import cache
from math import cos, hypot, sin
from statistics import median

from ... import readout, records
from .. import mixture
from ..channel_transfer import compact, transfer


def port(waves, first, kind):
    """Projected detector amplitude and unit direction aligned with that projection."""
    if kind == "total":
        direction = waves
    elif kind == "direct":
        direction = first
    elif kind == "repeat":
        direction = [z - v for z, v in zip(waves, first, strict=True)]
    else:
        raise ValueError(f"Unknown return direction {kind}")
    norm = hypot(*(abs(z) for z in direction))
    empty = [0j] * len(waves)
    if not norm:
        return empty, empty
    d = [z / norm for z in direction]
    q = sum(w.conjugate() * z for w, z in zip(d, waves, strict=True))
    if not q:
        return empty, empty
    projected = [w * q for w in d]
    return projected, [v / abs(q) for v in projected]


TICKS = 256
SPECTATORS = {"elastic", "survival", "pair", "half", "standing", "outside", "inside"}


def contact_factor(elastic, kind, ticks=TICKS):
    """Average over two independent finite contact records, including equal ticks."""
    if kind not in ("outside", "inside") or ticks < 1:
        raise ValueError(
            "Expected an inside or outside interval and positive tick count"
        )
    if elastic == 1:
        return 1
    counts = ticks * ticks
    # d=0 has N ordered pairs. There are 2(N-d) pairs for each nonzero delay d.
    amplitude = ticks * (elastic if kind == "outside" else 1)
    for d in range(1, ticks):
        fraction = (ticks - d if kind == "outside" else d) / ticks
        amplitude += 2 * (ticks - d) * elastic**fraction
    return amplitude / counts


def timing_error(elastic, ticks):
    """Composite trapezoid error of the complex amplitude against uniform contact time."""
    if ticks < 1:
        raise ValueError("The contact clock needs at least one tick")
    if elastic == 0:
        # Only the equal-tick histories can retain unit amplitude.
        return 1 / ticks
    x = abs(complex_log(elastic))
    return max(1, abs(elastic)) * (4 * x + 2 * x * x) / (12 * ticks * ticks)


def spectator(kind, elastic, spin, ticks=TICKS):
    if kind == "elastic":
        return elastic
    if kind == "survival":
        return abs(elastic)
    if kind == "pair":
        return int(spin == 2)
    if kind == "half":
        return complex_sqrt(elastic)
    if kind == "standing":
        return (1 + elastic) / 2
    if kind in ("outside", "inside"):
        return contact_factor(elastic, kind, ticks)
    return 1


def modes(run, kind, ticks=TICKS):
    detected, returned = deepcopy(run), deepcopy(run)
    for energy, blocks in run["partials"].items():
        for j, row in blocks.items():
            columns = row["columns"]
            first = [1j * c[4] for c in columns[1:]]
            det = detected["partials"][energy][j]["columns"][1:]
            ret = returned["partials"][energy][j]["columns"][1:]
            for spin in (2, 3):
                b, u = transfer._ports(columns, spin, row["flux_error"])
                waves = [complex(*c[spin]) for c in columns[1:]]
                direction = "total" if kind in SPECTATORS else kind
                p, w = port(waves, first, direction)
                eligible = spectator(kind, 1 + complex(*columns[0][spin]), spin, ticks)
                for d, r, v, z in zip(det, ret, p, w, strict=True):
                    d[spin] = (
                        [v.real, v.imag]
                        if b and u and (kind != "pair" or eligible)
                        else [0.0, 0.0]
                    )
                    coefficient = eligible * u * z
                    r[spin] = [coefficient.real, coefficient.imag]
    return detected, returned


@cache
def directions(path, kind, ticks=TICKS):
    return modes(readout.archive(path), kind, ticks)


def transform(run, angles, kind, prepared=None):
    d, w = prepared if prepared is not None else modes(run, kind)
    out = deepcopy(run)
    for e, alpha in angles.items():
        key = str(float(e))
        for j, row in out["partials"][key].items():
            for c, projected, source in zip(
                row["columns"][1:],
                d["partials"][key][j]["columns"][1:],
                w["partials"][key][j]["columns"][1:],
                strict=True,
            ):
                for spin in (2, 3):
                    z = (
                        complex(*c[spin])
                        + (cos(alpha) - 1) * complex(*projected[spin])
                        + sin(alpha) * complex(*source[spin])
                    )
                    c[spin] = [z.real, z.imag]
    return out


@cache
def training(path, kind, ticks=TICKS):
    run = readout.archive(path)
    prepared = directions(path, kind, ticks)
    return calibration_from_run(run, prepared)


def calibration_from_run(run, prepared):
    """Invert the same 25 measurements with directions supplied by this target."""
    rows = []
    for obs, mark in zip(
        mixture.measurements(),
        records.rows(mixture.HERE / "mixture_pixels.csv"),
        strict=True,
    ):
        x, y = int(mark["x"]), int(mark["center_y"])
        targets = {k: obs[k] for k in ("lower", "observed", "upper")}
        targets.update(
            pixel_lower=mixture.cross_section(x, y + 2),
            pixel_upper=mixture.cross_section(x, y - 2),
        )
        angle = obs["angle_deg"]
        curve = transfer.curve(run, 100, angle, "excitation", prepared)
        roots = {}
        for k, value in targets.items():
            try:
                roots[k] = curve.inverse(value)
            except ValueError:
                roots[k] = None
        rows.append(dict(angle_deg=angle, **roots))
    estimates = {}
    for k in targets:
        values = [r[k] for r in rows]
        estimates[k] = median(values) if all(v is not None for v in values) else None
    return estimates, rows


@cache
def model(path, kind, training_path=None, ticks=TICKS):
    alpha = training(training_path or path, kind, ticks)[0]["observed"]
    if alpha is None:
        raise ValueError(
            "The complete 25-angle increasing-branch calibration is unavailable"
        )
    run = readout.archive(path)
    return transform(
        run,
        {e: compact.orbital_angle(run, alpha, e) for e in map(float, run["partials"])},
        kind,
        directions(path, kind, ticks),
    )
