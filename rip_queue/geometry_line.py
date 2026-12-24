"""Resonance and angular sensitivity with the incident background held fixed."""

from simulator.job_budget import enter

if __name__ == "__main__":
    enter(exclusive=True)

import argparse
import json
from pathlib import Path
import numpy as np
from . import geometry_profile as g
from . import flight_scores as fs
from .data import save, sha
from .g_return import jsonable

gp = g.gp
rp = g.rp
ds = gp.ds
C = gp.C
H = ds.es.HARTREE
SHORT = 5.25 * (1 - 1 / 256)


def crossing(gap, length, angle=3 * np.pi):
    p = angle / length
    return (gap + p * p / (1 + np.sqrt(1 + (p / C) ** 2))) * H


def phase(energy, gap, length):
    k = energy / H - gap
    return length * np.sqrt(k * (2 + k / C**2))


def half(gap, length, a):
    return [crossing(gap, length, 3 * np.pi + s * np.arctan(a)) for s in (-1, 1)]


def intensity(a, phi):
    return a * a / (a * a + np.tan(phi) ** 2)


def grid():
    return np.unique(
        np.r_[
            54.4,
            54.39,
            54.41,
            54.3944,
            54.3943,
            54.3945,
            54.394,
            54.395,
            54.396,
            54.392,
            54.398,
            54.402,
            54.404,
            54.406,
            54.408,
            crossing(0.375, SHORT),
            np.round(np.linspace(54.3939, 54.3949, 101), 7),
            np.round(np.linspace(54.39, 54.41, 101), 7),
        ]
    )


def at(det, shape, law, rate, x, energies, mode="all"):
    """Vary only the dynamical propagation phases. No interpolation of S or the ports."""
    p = rp.Profile(det, shape)
    a, phase0, u = p.inputs(np.array([law]), np.array([rate]))
    travel = p.wave[int(rp.RESOLVED[law])] * (np.pi if rp.ARC[law] else 1.0)
    phase0 = phase0 + x * travel
    kinetic = p.wave[1] / shape.radius
    k = kinetic**2 / (1 + np.sqrt(1 + (kinetic / C) ** 2))
    if not rp.RESOLVED[law]:
        weights = p.axes[1] ** 2
    length = shape.radius * (np.pi if rp.ARC[law] else 1.0) * (1 + x)
    result = []
    worst = 0.0
    for i in range(0, len(energies), 48):
        t = k + (energies[i : i + 48, None, None, None] - 54.4) / H
        if np.any((kinetic > 0) & (t <= 0)):
            raise ValueError("Channel closure in phase scan")
        q = np.sqrt(np.maximum(0, t) * (2 + t / C**2))
        shift = np.where(kinetic > 0, q - kinetic, 0)
        if mode == "visible":
            shift = np.where(np.abs(k - (54.4 / H - 0.375)) < 1e-8, shift, 0)
        elif mode != "all":
            raise ValueError(mode)
        if not rp.RESOLVED[law]:
            shift = (weights * shift).sum(axis=-1, keepdims=True)
        v = rp.return_delta(p.b, a, phase0 + length * shift, u)
        worst = max(worst, abs((abs(p.b + v) ** 2).sum(axis=-1) - 1).max())
        result.append(p.counts(np.take_along_axis(v, p.ix[None], axis=-1)))
    if worst > 1e-8:
        raise ArithmeticError("Unbalanced wave")
    return np.concatenate(result), worst


def widths(det, rate):
    shape = rp.SHAPES[203]
    p = rp.Profile(det, shape)
    a = p.inputs(np.array([96]), np.array([rate]))[0][0]
    rows = []
    for h, (j, w) in enumerate(det.packets.items()):
        gap = w["orbitals"][w["visible"][2], 2] - w["orbitals"][0, 2]
        for s in (0, 1):
            ix = np.flatnonzero(w["labels"][:, 0] == w["visible"][2])
            alpha = a[h, s, ix[0]]
            left, right = half(gap, SHORT, alpha)
            weight = (
                np.pi
                * (2 * j + 1)
                / (2 * 54.4 / H)
                * ds.WEIGHT[s]
                * np.sum(abs(w["start"][s, ix]) ** 2)
            )
            center = crossing(gap, SHORT)
            rows.append(
                dict(
                    j=j,
                    spin=s,
                    weight=weight,
                    alpha=alpha,
                    center=center,
                    left=left,
                    right=right,
                    width_meV=1000 * (right - left),
                    nominal=intensity(alpha, phase(54.4, gap, SHORT)),
                )
            )
    return rows


def summary(counts, energies):
    y = counts[..., 0] / counts[..., 1]
    err = ds.et.signed(fs.km.ROWS, y)
    y0 = counts[np.flatnonzero(energies == 54.4).item()]
    tests = {}
    for h in (0.002, 0.004, 0.006, 0.008, 0.01):
        sides = [
            counts[
                np.flatnonzero(np.isclose(energies, 54.4 + d, rtol=0.0, atol=1e-10))[0]
            ]
            for d in (-h, h)
        ]
        z = gp.fm.rb.fold(sides[0], y0, sides[1])
        tests[str(h)] = dict(
            counts=z, signed=ds.et.signed(fs.km.ROWS, z[:, 0] / z[:, 1])
        )
    return dict(
        passes=(abs(err[:, fs.km.ALL]) <= 1).sum(axis=1),
        counts=counts[:, fs.HIGHLIGHTS],
        signed=err[:, fs.HIGHLIGHTS],
        fold=tests,
    )


def study(source, extra, out):
    base = json.loads(gp.ROOT.read_bytes())["coherent"]["all"]
    energies = grid()
    info = dict(
        code=sha(__file__),
        source=sha(gp.ROOT),
        energies=energies,
        rows=fs.HIGHLIGHTS,
        targets={},
        fits={},
        defect=0.0,
    )
    for j, n in enumerate(gp.fm.BOTH):
        det = ds.et.search.Detector(ds.sw.LOCAL, extra, n, 54.4)
        counts = np.zeros((len(energies), 106, 2))
        center = np.array(base["details"]["counts"])[0, j]
        for index, w in base["weights"]:
            family, i = divmod(index, g.STRIDE)
            shape, law = divmod(i, 192)
            path = source / f"{shape:03d}.npz"
            info["fits"][path.name] = sha(path)
            with np.load(path, allow_pickle=False) as rec:
                rate = rec["rate"][law]
            branches = (
                [(0.0, 1.0)]
                if family == 0
                else [
                    (-gp.fm.SPREAD[family - 5], 0.25),
                    (0.0, 0.5),
                    (gp.fm.SPREAD[family - 5], 0.25),
                ]
            )
            for x, mass in branches:
                z, defect = at(det, rp.SHAPES[shape], law, rate, x, energies)
                info["defect"] = max(info["defect"], defect)
                counts += w * mass * z
                if index == 469152 and x < 0:
                    sector = widths(det, rate)
                    z2, err = at(
                        det, rp.SHAPES[shape], law, rate, x, energies, "visible"
                    )
                    info["defect"] = max(info["defect"], err)

                    def difference(y):
                        return w * mass * (y - y[energies == 54.4])

                    short = difference(z)
                    visible = difference(z2)
        np.testing.assert_allclose(
            counts[energies == 54.4][0], center, atol=2e-9, rtol=0
        )
        results = {
            key: summary(v, energies)
            for key, v in [
                ("all", counts),
                ("without-short", counts - short),
                ("short", center + short),
                ("visible", center + visible),
            ]
        }
        info["targets"][str(n)] = dict(widths=sector, results=results)
        print(n, info["defect"], flush=True)
    save(out, jsonable(info))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for k in ("source", "extra", "out"):
        parser.add_argument(k, type=Path)
    study(**vars(parser.parse_args()))
