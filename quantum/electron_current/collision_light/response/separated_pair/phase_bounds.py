"""Interval extension of the normalized 2p density matrix across every shell strength."""

import argparse
import numpy as np
from ... import generate, readout
from ..pair_contact import diagnostics
from . import build, material as m, phase


def ratio_bounds(mid, error, den_low, den_high):
    z = np.stack(
        [(mid + s * error) / den for s in (-1, 1) for den in (den_low, den_high)]
    )
    return z.min(axis=0), z.max(axis=0)


def study(cells, d=1, orders=m.PRIMARY, n=34):
    rows = list(phase.observations())
    angles = sorted({r["angle"] for r in rows})
    tag = build.tag(d, orders)
    f = readout.archive(m.DATA / f"fit-{tag}.json")
    det, *_ = m.prepare(n, 16.5, angles, d, orders, f["scale"])
    saved = readout.archive(m.DATA / "phase-columns.json")[str(n)][tag]
    return enclose(det, rows, f, saved, cells)


def enclose(det, rows, f, saved, cells):
    angles = sorted({r["angle"] for r in rows})
    edges = np.linspace(-1, 1, cells + 1)
    gs = (edges[1:] + edges[:-1]) / 2
    strength = f["primary"]["strength"]
    spins = np.array([0.25, 0.75])
    delta = np.stack([s.slope / cells + s.remainder for s in det.spin], axis=-1)[
        :, 1:, :
    ]
    amps = det.spin[0].base + np.stack(
        [s.change(np.r_[gs, strength]) for s in det.spin], axis=-1
    )
    amps = amps[:, :, 1:, :]
    p = (abs(amps) ** 2) @ spins
    denom = p[:, :, 0] + 2 * p[:, :, 1]
    coherence = (amps[:, :, 1] * np.conjugate(amps[:, :, 0])) @ spins
    predictions = {
        "lam": p[:, :, 0] / denom,
        "real": coherence.real / denom,
        "imag": coherence.imag / denom,
    }
    lo = (np.maximum(0, abs(amps[:-1]) - delta) ** 2) @ spins
    hi = ((abs(amps[:-1]) + delta) ** 2) @ spins
    dmin = lo[:, :, 0] + 2 * lo[:, :, 1]
    dmax = hi[:, :, 0] + 2 * hi[:, :, 1]
    if np.min(dmin) <= 0:
        raise ValueError("The magnetic trace must be positive")
    bounds = {"lam": (lo[:, :, 0] / dmax, hi[:, :, 0] / dmin)}
    ae = abs(amps[:-1])
    err = (
        ae[:, :, 0] * delta[:, 1]
        + ae[:, :, 1] * delta[:, 0]
        + delta[:, 1] * delta[:, 0]
    ) @ spins
    for name, q in [("real", coherence.real), ("imag", coherence.imag)]:
        bounds[name] = ratio_bounds(q[:-1], err, dmin, dmax)
    by_angle = {}
    joined = np.ones(cells, dtype=bool)
    joint_reference = np.ones(cells, dtype=bool)
    two = np.ones(cells, dtype=bool)
    for r in rows:
        k = r["parameter"]
        a = r["angle"]
        i = angles.index(a)
        v = float(predictions[k][-1, i])
        low, high = bounds[k][0][:, i], bounds[k][1][:, i]
        if abs(v - saved[str(a)][k]) > 2e-10:
            raise ArithmeticError("Direct and bounded phase conventions differ")
        hits = (low <= r["upper"]) & (high >= r["lower"])
        joined &= hits
        if r["lower"] <= r["wang"] <= r["upper"]:
            joint_reference &= hits
        two &= (low <= 2 * r["upper"] - r["observed"]) & (
            high >= 2 * r["lower"] - r["observed"]
        )
        extra = (low <= r["outer_bar"][1]) & (high >= r["outer_bar"][0])
        by_angle[f"{a}_{k}"] = dict(
            inside=diagnostics.intervals(hits, edges),
            outer_picks=diagnostics.intervals(extra, edges),
            reference_all_picks=r["inner_bar"][0] <= r["wang_range"][0]
            and r["wang_range"][1] <= r["inner_bar"][1],
            enclosure=[float(np.min(low)), float(np.max(high))],
            frozen=v,
            reference=r["wang"],
            outer_bar=r["outer_bar"],
            nominal_bar=[r["lower"], r["upper"]],
        )
    return dict(
        cells=cells,
        rows=by_angle,
        whole_one=diagnostics.intervals(joined, edges),
        reference_passing_one=diagnostics.intervals(joint_reference, edges),
        whole_two_outer=diagnostics.intervals(two, edges),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8192)
    a = p.parse_args()
    generate.save_json(m.DATA / "phase-bounds.json", study(a.cells))
