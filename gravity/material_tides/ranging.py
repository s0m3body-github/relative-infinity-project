"""Propagate low-degree lunar tidal range-rate variations along the two public GRAIL orbits."""

import argparse
import csv
from datetime import date
from contextlib import closing
import json
from pathlib import Path
import numpy as np
from jplephem.pck import PCK
from jplephem.spk import SPK
from scipy.interpolate import CubicSpline
from scipy.spatial.transform import Rotation
from .angular import sector_matrix
from .geometry import EARTH_GM, SUN_GM, projected_gradient, spacecraft, tide
from .orbits import PHASES
from .extract_tables import DATA

MOON_GM = 4.902800118e12
N_GLOBAL = 20  # Seven native tidal orders, twelve static harmonics and one mixed tide.
N_STATE = N_GLOBAL + 6 + 15


def unit(v):
    return v / np.linalg.norm(v, axis=-1, keepdims=True)


def jacobian(pos, mu):
    n = unit(pos)
    return (
        mu
        / np.linalg.norm(pos, axis=-1)[:, None, None] ** 3
        * (3 * n[:, :, None] * n[:, None, :] - np.eye(3))
    )


def rk4(x, v, h, h0, hm, h1, f0, fm, f1):
    """Fourth-order first variation of position and speed under a time-dependent field."""
    a1 = h0 @ x + f0
    v2 = v + (h / 2) * a1
    a2 = hm @ (x + (h / 2) * v) + fm
    v3 = v + (h / 2) * a2
    a3 = hm @ (x + (h / 2) * v2) + fm
    v4 = v + h * a3
    a4 = h1 @ (x + h * v3) + f1
    return x + (h / 6) * (v + 2 * v2 + 2 * v3 + v4), v + (h / 6) * (
        a1 + 2 * a2 + 2 * a3 + a4
    )


def circle_check():
    """An infinitesimal time shift of a unit circular Kepler orbit is an exact tangent solution."""

    def error(n):
        t = np.linspace(0, 1, 2 * n + 1)
        pos = np.column_stack([np.cos(t), np.sin(t), 0 * t])
        H = jacobian(pos, 1)
        x = np.array([[0.0], [1.0], [0.0]])
        v = np.array([[-1.0], [0.0], [0.0]])
        for i in range(0, 2 * n, 2):
            x, v = rk4(x, v, 1 / n, H[i], H[i + 1], H[i + 2], 0, 0, 0)
        return float(
            np.linalg.norm(v[:, 0] + pos[-1])
            + np.linalg.norm(x[:, 0] - [-np.sin(1), np.cos(1), 0])
        )

    return dict(coarse_relative_error=error(8), fine_relative_error=error(16))


def fields(pos, velocity, rot, u, forward, back):
    body = np.einsum("tji,tj->ti", rot, pos)
    grad = {}
    for l in (2, 3):
        body_grad = np.stack(
            [
                projected_gradient(l, body, np.broadcast_to(e, body.shape))
                for e in np.eye(3)
            ],
            axis=1,
        )
        grad[l] = rot @ body_grad
    shape = (len(pos), 3)
    force = np.zeros((*shape, N_STATE))
    col = 0
    for l in (2, 3):
        modes = grad[l] * u[l][:, None, :]
        force[:, :, col] = modes[:, :, 0]
        col += 1
        for i in range(1, 2 * l + 1, 2):
            force[:, :, col] = modes[:, :, i : i + 2].sum(axis=2)
            col += 1
    force[:, :, 7:19] = np.concatenate([grad[2], grad[3]], axis=2)
    force[:, :, 19] = (grad[3] @ forward[:, :, None] + grad[2] @ back[:, :, None])[
        :, :, 0
    ]
    # Free periodic accelerations in radial, transverse, normal coordinates of each real orbit.
    radial = unit(pos)
    normal = unit(np.cross(pos, velocity))
    transverse = np.cross(normal, radial)
    node = unit(np.cross(np.array([0.0, 0.0, 1.0]), normal))
    c = (node * radial).sum(1)
    s = (np.cross(normal, node) * radial).sum(1)
    phase = np.column_stack([np.ones(len(pos)), c, s, c * c - s * s, 2 * s * c])
    frame = np.stack([radial, transverse, normal], axis=2)
    force[:, :, N_GLOBAL + 6 :] = (
        frame[:, :, :, None] * phase[:, None, None, :]
    ).reshape(*shape, 15)
    return jacobian(pos, MOON_GM), force


def inputs(jd, positions, spk, pck):
    stride = 4  # RK4 evaluations every 90 s for 180 s integration over six-minute orbit samples.
    fine_index = np.arange((len(jd) - 1) * stride + 1, dtype=float) / stride
    epochs = jd[0] + fine_index / 240
    mat = Rotation.from_euler(
        "ZXZ", pck.compute(2451545.0, epochs - 2451545.0, False).T
    ).as_matrix()
    moon = spk[3, 301].compute(epochs)
    earth = np.einsum("tji,tj->ti", mat, (spk[3, 399].compute(epochs) - moon).T) * 1000
    sun = (
        np.einsum(
            "tji,tj->ti",
            mat,
            (spk[0, 10].compute(epochs) - spk[0, 3].compute(epochs) - moon).T,
        )
        * 1000
    )
    u = {l: tide(l, earth, EARTH_GM) + tide(l, sun, SUN_GM) for l in (2, 3)}
    forward = u[2] @ np.array(sector_matrix(2, 3, 0), float).T
    back = (7 / 5) * u[3] @ np.array(sector_matrix(3, 2, 0), float).T
    force = []
    nodes = []
    for track in positions:
        spline = CubicSpline(np.arange(len(jd), dtype=float) * 360, track)
        pos = spline(fine_index * 360)
        vel = spline(fine_index * 360, 1)
        nodes.append((pos[::stride].copy(), vel[::stride].copy()))
        force.append(fields(pos, vel, mat, u, forward, back))
    delta = nodes[1][0] - nodes[0][0]
    n = unit(delta)
    vel = nodes[1][1] - nodes[0][1]
    ndot = (vel - n * (n * vel).sum(1)[:, None]) / np.linalg.norm(delta, axis=1)[
        :, None
    ]
    return n, ndot, force


def remove_nuisance(global_signals, local, weight):
    weighted = local * weight[:, None] ** 0.5
    scale = np.linalg.norm(weighted, axis=0)
    design = weighted[:, scale > 0] / scale[scale > 0]
    basis, s, _ = np.linalg.svd(design, full_matrices=False)
    rank = int((s > s[0] * 1e-10).sum())
    basis = basis[:, :rank]
    y = global_signals * weight[:, None] ** 0.5
    return y - basis @ (basis.T @ y), rank


def arcs(n, ndot, force, weights, days, step, empirical, starts=None):
    size = 240 * days
    if starts is None:
        starts = np.arange(0, len(n), size)
    length = np.minimum(size, len(n) - starts)
    width = int(max(length))
    batch = len(starts)
    read = np.zeros((2, batch, width, N_STATE))
    for craft, (hess, field) in enumerate(force):
        x = np.zeros((batch, 3, N_STATE))
        v = x.copy()
        x[:, :, N_GLOBAL : N_GLOBAL + 3] = np.eye(3)
        v[:, :, N_GLOBAL + 3 : N_GLOBAL + 6] = np.eye(3)
        for t in range(width):
            live = np.flatnonzero(t < length)
            ix = starts[live] + t
            read[craft, live, t] = (
                n[ix, None, :] @ v[live] + ndot[ix, None, :] @ x[live]
            )[:, 0, :]
            live = np.flatnonzero(t + 1 < length)
            if live.size:
                ix = 4 * (starts[live] + t)
                xp, vp = x[live], v[live]
                for offset in range(0, 4, step):
                    first = ix + offset
                    mid = first + step // 2
                    last = first + step
                    xp, vp = rk4(
                        xp,
                        vp,
                        90 * step,
                        hess[first],
                        hess[mid],
                        hess[last],
                        field[first],
                        field[mid],
                        field[last],
                    )
                x[live], v[live] = xp, vp
    output = {kind: [] for kind in empirical}
    ranks = {kind: [] for kind in empirical}
    for i, (start, count) in enumerate(zip(starts, length)):
        a, b = read[:, i, :count]
        global_signals = b[:, :N_GLOBAL] - a[:, :N_GLOBAL]
        for kind in empirical:
            stop = N_STATE if kind == "empirical" else N_GLOBAL + 6
            local = np.column_stack(
                [np.ones(count), -a[:, N_GLOBAL:stop], b[:, N_GLOBAL:stop]]
            )
            filtered, rank = remove_nuisance(
                global_signals, local, weights[start : start + count]
            )
            output[kind].append(filtered)
            ranks[kind].append(rank)
    return output, ranks


def fit(rows, weight_sum, ranks):
    data = np.concatenate(rows)
    x, y = data[:, :19], data[:, 19]

    def solve(x):
        scale = np.linalg.norm(x, axis=0)
        c, _, rank, s = np.linalg.lstsq(x / scale, y, rcond=1e-12)
        if rank != len(scale):
            raise ValueError("Low-degree global range-rate solution is rank deficient")
        c /= scale
        return (
            c,
            float(np.linalg.norm(y - x @ c) / np.sqrt(weight_sum)),
            float(s[0] / s[-1]),
        )

    c, rms, condition = solve(x)
    _, common, _ = solve(np.column_stack([x[:, :3].sum(1), x[:, 3:7].sum(1), x[:, 7:]]))
    return dict(
        k2=c[:3].tolist(),
        k3=c[3:7].tolist(),
        unresolved_rate_m_s=rms,
        common_rate_m_s=common,
        arcs=len(ranks),
        local_rank_range=[min(ranks), max(ranks)],
        scaled_condition=condition,
    )


def april_transfer(global_arcs, dated_arcs):
    # Permanent mixed gravity is absorbed by the common recovered static field.
    # Hold the common degree-two tide and this static field during a per-arc k3 solve.
    data = np.concatenate(global_arcs)
    design = np.column_stack([data[:, :3].sum(1), data[:, 3:7].sum(1), data[:, 7:19]])
    scale = np.linalg.norm(design, axis=0)
    coeff = np.linalg.lstsq(design / scale, data[:, 19], rcond=1e-12)[0] / scale
    result = {}
    for key, local in dated_arcs.items():
        values = []
        for arc in local:
            native = arc[:, 3:7].sum(1)
            mixed = arc[:, 19] - arc[:, 7:19] @ coeff[2:] - arc[:, :3].sum(1) * coeff[0]
            values.append(float(native @ mixed / (native @ native)))
        result[key] = values
    return result


def reconstruct(raw, spk_path, pck_path, out, marks):
    jd, phase, a, b = spacecraft(raw)
    weights = np.where(phase == "PM", 1.0, 0.9)
    weights[np.isin(np.floor(jd - 0.5).astype(int), [2456066, 2456069])] *= 0.25
    jobs = [
        (2, 2, ["empirical", "states"]),
        (2, 4, ["empirical"]),
        (3, 2, ["empirical"]),
    ]
    combined = {}
    ranks = {}
    dated = {}
    with marks.open(newline="") as stream:
        dates = [r["date"] for r in csv.DictReader(stream)]
    with SPK.open(str(spk_path)) as spk, closing(PCK.open(str(pck_path))) as pk:
        seg = next(
            s for s in pk.segments if s.initial_jd <= jd[0] and s.final_jd >= jd[-1]
        )
        for name, _, _ in PHASES:
            mask = phase == name
            n, dn, force = inputs(jd[mask], (a[mask], b[mask]), spk, seg)
            for days, step, kinds in jobs:
                data, rank = arcs(n, dn, force, weights[mask], days, step, kinds)
                for k in kinds:
                    key = f"range_{days}d_" + ("coarse" if step == 4 else k)
                    combined.setdefault(key, []).extend(data[k])
                    ranks.setdefault(key, []).extend(rank[k])
            if name == "PM":
                marked = np.array(
                    [
                        round(
                            (
                                date.fromisoformat(d).toordinal()
                                + 1721424.5
                                - jd[mask][0]
                            )
                            * 240
                        )
                        for d in dates
                    ]
                )
                for key, days, offset in [
                    ("centered_2d", 2, -240),
                    ("starting_2d", 2, 0),
                    ("ending_2d", 2, -480),
                    ("centered_3d", 3, -360),
                ]:
                    result, _ = arcs(
                        n,
                        dn,
                        force,
                        weights[mask],
                        days,
                        2,
                        ["empirical"],
                        marked + offset,
                    )
                    dated[key] = result["empirical"]
            del force
    result = dict(
        epochs=len(jd),
        orbit_sample_seconds=360,
        primary_step_seconds=180,
        circle_check=circle_check(),
        fits={
            key: fit(blocks, weights.sum(), ranks[key])
            for key, blocks in combined.items()
        },
        april_dates=dates,
        april_transfer=april_transfer(combined["range_2d_empirical"], dated),
    )
    out.mkdir(parents=True, exist_ok=True)
    (out / "range_geometry.json").write_text(
        json.dumps(result, indent=2, allow_nan=False) + "\n"
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for key in ("raw", "spk", "pck", "out"):
        p.add_argument("--" + key, required=True, type=Path)
    p.add_argument("--marks", type=Path, default=DATA / "grail_april.csv")
    opt = p.parse_args()
    reconstruct(opt.raw, opt.spk, opt.pck, opt.out, opt.marks)
