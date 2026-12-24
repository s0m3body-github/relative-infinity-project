"""Enclose continuous shell strengths for directional counts and the absolute optical total."""

import argparse
import numpy as np
from ... import generate, readout
from ..angular_exchange import primary
from ..pair_contact import diagnostics, uncertainty
from ..prompt_light import scale
from . import build, material as m


def scan(n, d, orders, cells, all_energies):
    key = build.tag(d, orders)
    f = readout.archive(m.DATA / f"fit-{key}.json")

    def problem(n, e, work, angles, scale):
        return (*m.prepare(n, e, angles, d, orders, scale), m.outgoing)

    result = (
        diagnostics.scan(n, None, f, cells, problem=problem) if all_energies else {}
    )
    rows = [r for r in primary.points("orbitals") if r.channel == "two_p"]
    angles = [r.angle for r in rows]
    det, ss, direct, _, _, _ = m.prepare(n, 54.4, angles, d, orders, f["scale"])
    saved = readout.archive(m.DATA / f"n{n}-54.4-{key}.json")["laws"]["separated"][
        "totals"
    ]["224"]["2p"]
    return optical_bounds(det, ss, direct, f, rows, saved, cells, result)


def optical_bounds(det, ss, direct, f, rows, saved, cells, result):
    angles = [r.angle for r in rows]
    polynomial, slope, rem = uncertainty.projected_curve(direct, ss, f["scale"])
    centres = np.linspace(-1 + 1 / cells, 1 - 1 / cells, cells)
    counts = det.roots(centres)
    err = det.error(1 / cells)
    low = np.maximum(0, counts - err) ** 2
    high = (counts + err) ** 2
    q = np.polynomial.polynomial.polyval(centres, polynomial)
    dq = slope / cells + rem
    if np.min(q) <= dq:
        raise ArithmeticError("Unbounded ratio to optical intensity")
    optical = scale.compatibility()["james_interval"]
    pred = np.polynomial.polynomial.polyval(f["primary"]["strength"], polynomial)
    if abs(pred - saved) > rem:
        raise ArithmeticError("Integrated detectors disagree")
    result["optical"] = dict(
        absolute_optical_interval=optical,
        total_enclosure=[float(q.min() - dq), float(q.max() + dq)],
        polynomial=polynomial.tolist(),
        derivative_bound=slope,
        remainder=rem,
        direct_crosscheck=abs(pred - saved),
        angles={},
    )
    for i, r in enumerate(rows):
        shape = [
            float(np.min(low[:, i, 1] / (q + dq))),
            float(np.max(high[:, i, 1] / (q - dq))),
        ]
        required = (r.observed - r.two_sd) / optical[1]
        result["optical"]["angles"][r.angle] = dict(
            shape=shape,
            required_lower=required,
            shortfall=r.observed - r.two_sd - shape[1] * optical[1],
        )
    i = angles.index(100)
    result["backward_sum"] = [float(low[:, i, 2].min()), float(high[:, i, 2].max())]
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--states", type=int, default=34)
    p.add_argument("--distance", type=float, default=1)
    p.add_argument("--orders", type=int, nargs=2, default=m.PRIMARY)
    p.add_argument("--cells", type=int, default=8192)
    p.add_argument("--all", action="store_true")
    a = p.parse_args()
    generate.save_json(
        m.DATA / f"bounds-{a.states}-{build.tag(a.distance,a.orders)}.json",
        dict(scan(a.states, a.distance, a.orders, a.cells, a.all), cells=a.cells),
    )
