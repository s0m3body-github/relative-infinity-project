"""Propagate uncertain training counts to the integrated 2p signal and audit the historical inversions."""

import argparse
from math import pi
import numpy as np
from ... import generate, readout
from ..material_channels import calibration, integrals
from ..spectral_target import intervals, reduce
from . import diagnostics, fit, model


def integrated_curve(work, scale):
    _, d, data = reduce.load(34, 40, 54.4, work)
    return projected_curve(d, [model.sectors(data, d), None], scale)


def projected_curve(d, sectors, scale):
    """Polynomial integrated count and derivative bound for each evolving spin."""
    ss = sectors[0]
    proj = integrals.generate_projector(d, 224)
    target = next(int(k) for k, v in d["targets"].items() if v == [1, 0])
    tail = proj["born_totals"][str(target)]
    constant = 0.0
    slope = 0.0
    polys = []
    error = 0.0
    for J, sec in ss.items():
        wt = pi * (2 * J + 1) / d["ki"] ** 2
        for (a, j, first), (b, k, r, i) in zip(
            d["born"][str(J)], proj["projected"][str(J)], strict=True
        ):
            if a != target:
                continue
            if (a, j) != (b, k):
                raise ArithmeticError("Unmatched Born column")
            idx = sec.labels.index((a, j))
            born = complex(r, i)
            tail -= wt * abs(born) ** 2
            base = sec.incident[idx] + born - 1j * first
            for spin, (group, fraction) in enumerate(zip(sectors, (.25, .75), strict=True)):
                if group is None:
                    constant += fraction * wt * abs(base[spin]) ** 2
                    continue
                sector = group[J]
                c = sector.vectors[idx] * sector.singlet
                omega = pi * sector.eigen / scale
                sup = abs(base[spin]) + 2 * sum(abs(c))
                slope += 2 * fraction * wt * sup * np.dot(abs(c), omega)
                coeff = [base[spin]]
                term = c.copy()
                for order in range(1, 151):
                    term = term * (1j * omega / order)
                    rem = sum(abs(term))
                    if rem < 2e-14:
                        error += fraction * wt * (2 * sup + rem) * rem
                        break
                    coeff.append(sum(term))
                else:
                    raise ArithmeticError("The integrated curve needs more terms")
                polys.append(fraction * wt * np.convolve(np.conjugate(coeff), coeff).real)
    coeff = np.zeros(max(map(len, polys)))
    for p in polys:
        coeff[: len(p)] += p
    coeff[0] += tail + constant
    return coeff, slope, error + 2e-10


def run(work, cells):
    f = readout.archive(fit.DATA / "fit.json")
    rows = list(calibration.targets())
    d, *_ = model.prepare(34, 100, work, [r["angle_deg"] for r in rows], f["scale"])
    curve = integrated_curve(work, f["scale"])
    saved = readout.archive(fit.DATA / "n34-54.4.json")["laws"]["pair"]["totals"]["224"]["2p"]
    return enclose(d, rows, f, cells, curve, saved)


def enclose(d, rows, f, cells, curve, saved):
    edges = np.linspace(-1, 1, cells + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    roots = d.roots(centres)[:, :, 2]
    error = d.error(1 / cells)[:, 2]
    low = np.maximum(0, roots - error) ** 2
    high = (roots + error) ** 2
    obs = np.array([r["observed"] for r in rows])
    below = obs - np.array([r["lower"] for r in rows])
    above = np.array([r["upper"] for r in rows]) - obs
    anchors = (
        d.roots(np.r_[np.linspace(-1, 1, 65), f["primary"]["strength"]])[:, :, 2] ** 2
    )
    qc, slope, rem = curve
    q = np.polynomial.polynomial.polyval(centres, qc)
    margin = slope / cells + rem

    def box(mask):
        return [float(min(q[mask]) - margin), float(max(q[mask]) + margin)]

    predicted = float(np.polynomial.polynomial.polyval(f["primary"]["strength"], qc))
    if abs(predicted - saved) > rem:
        raise ArithmeticError(
            "The integrated polynomial disagrees with direct projection"
        )
    missing = {k: [] for k in ("lower", "observed", "upper")}
    for j, r in enumerate(rows):
        for k in missing:
            if r[k] < min(low[:, j]) or r[k] > max(high[:, j]):
                missing[k].append(
                    dict(
                        angle=r["angle_deg"],
                        requested=r[k],
                        enclosure=[float(min(low[:, j])), float(max(high[:, j]))],
                    )
                )
    result = {}
    for name, prefix in (("one_bar", ""), ("two_pixels", "pixel_")):
        xmin, xmax = (
            np.array([r[prefix + k] for r in rows]) for k in ("lower", "upper")
        )
        allowed = np.ones(cells, dtype=bool)
        for anchor in anchors:
            change = intervals.minimum_loss_change(
                low,
                high,
                anchor,
                xmin,
                xmax,
                below,
                above,
                minimum=np.minimum,
                maximum=np.maximum,
            )
            allowed &= np.sum(change, axis=1) <= 1e-8
        result[name] = dict(
            strengths=diagnostics.intervals(allowed, edges), integrated_2p=box(allowed)
        )
    return dict(
        cells=cells,
        enclosures=result,
        arbitrary_strength=box(np.ones(cells, dtype=bool)),
        integrated_polynomial=qc.tolist(),
        derivative_bound=slope,
        integral_remainder=rem,
        direct_crosscheck=abs(predicted - saved),
        missing_training_inverses=missing,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8192)
    a = p.parse_args()
    generate.save_json(fit.DATA / "uncertainty.json", run(reduce.WORK, a.cells))
