"""Which differential channels must change if the optical total and angular counts are retained?"""

import argparse
from itertools import combinations
from math import cos, pi, radians
import numpy as np
from ... import generate, readout
from ..angular_exchange import primary
from ..prompt_light import scale
from ..spectral_target import reduce
from . import fit, model, physics


def gain_test(work, cells):
    f = readout.archive(fit.DATA / "fit.json")
    qc = readout.archive(fit.DATA / "uncertainty.json")
    rows = [r for r in primary.points("orbitals") if r.channel == "two_p"]
    angles = [r.angle for r in rows]
    det, *_ = model.prepare(34, 54.4, work, angles, f["scale"])
    edges = np.linspace(-1, 1, cells + 1)
    centres = 0.5 * (edges[1:] + edges[:-1])
    roots = det.roots(centres)[:, :, 1]
    error = det.error(1 / cells)[:, 1]
    pmin = np.maximum(0, roots - error) ** 2
    pmax = (roots + error) ** 2
    q = np.polynomial.polynomial.polyval(centres, qc["integrated_polynomial"])
    dq = qc["derivative_bound"] / cells + qc["integral_remainder"]
    qlo, qhi = q - dq, q + dq
    if np.min(qlo) <= 0:
        raise ArithmeticError("The normalization must remain positive")
    optical = scale.compatibility()["james_interval"]
    # Table VIII prints the integrated 2p row in pi a0^2 and the angular rows in a0^2/sr.
    cco_total = 0.815 * pi
    allowed = {}
    for i, r in enumerate(rows):
        low, high = r.observed - r.two_sd, r.observed + r.two_sd
        needed = [max(0, low) / optical[1], high / optical[0]]
        shape = [float(min(pmin[:, i] / qhi)), float(max(pmax[:, i] / qlo))]
        possible = (pmin[:, i] / qhi <= needed[1]) & (pmax[:, i] / qlo >= needed[0])
        allowed[r.angle] = dict(
            cco_shape=r.reference / cco_total,
            cco_joint_gain_feasible=needed[0] <= r.reference / cco_total <= needed[1],
            shape_enclosure=shape,
            required_shape=needed,
            all_gains_excluded=not bool(np.any(possible)),
            smallest_forward_shortfall_after_matching_optics=low
            - optical[1] * shape[1],
            observed=r.observed,
            printed_width=r.two_sd,
            reference=r.reference,
            reference_inside=low <= r.reference <= high,
        )
    return dict(
        cells=cells,
        absolute_optical_interval=optical,
        cco_total=cco_total,
        cco_source="https://doi.org/10.1103/PhysRevA.41.5916",
        angles=allowed,
    )


def single_wave(rows):
    results = {}
    for kind, old in rows.items():
        labels = old["reference_passing"]["keys"]
        angles = {k: int(k.removeprefix("sum").removeprefix("ratio")) for k in labels}
        polynomials = {}
        for angle in set(angles.values()):
            x = 0.0 if angle == 90 else cos(radians(angle))
            p = [1.0, x]
            for j in range(2, 113):
                p.append(((2 * j - 1) * x * p[-1] - (j - 1) * p[-2]) / j)
            polynomials[angle] = p
        excluded = {}
        for group in ("sums", "ratios", "reference_passing"):
            keys = old[group]["keys"]
            passes = {}
            failures = []
            for j in range(113):
                rings = {}
                blocked = []
                for k in keys:
                    re, im, lo, hi = old["rings"][k]
                    c = complex(re, im)
                    factor = polynomials[angles[k]][j]
                    if factor == 0:
                        if not lo <= abs(c) <= hi:
                            blocked.append(k)
                    else:
                        rings[k] = (c / factor, lo / abs(factor), hi / abs(factor))
                if blocked:
                    failures.append(dict(j=j, fixed=blocked))
                    continue
                z = physics.witness(list(rings.values()))
                if z is not None:
                    passes[j] = [z.real, z.imag]
                    continue
                # A positive slack is an immediate exclusion independent of the complex phase.
                gaps = []
                for k, v in combinations(rings, 2):
                    c, l, h = rings[k]
                    d, b, t = rings[v]
                    distance = abs(c - d)
                    gaps.append(
                        (
                            max(distance - h - t, l - distance - t, b - distance - h),
                            k,
                            v,
                        )
                    )
                margin, k, v = max(gaps)
                failures.append(
                    dict(j=j, pair=[k, v], gap=margin)
                    if margin > 0
                    else dict(j=j, boundary_test=True)
                )
            excluded[group] = dict(witnesses=passes, failures=failures)
        results[kind] = excluded
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8192)
    a = p.parse_args()
    angular = readout.archive(fit.DATA / "diagnostics34.json")["isotropic"]
    generate.save_json(
        fit.DATA / "repair.json",
        dict(gain=gain_test(reduce.WORK, a.cells), partial=single_wave(angular)),
    )
