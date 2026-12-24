"""Constrain an altered ground-pair transfer and a virtual return with H-minus."""

from functools import lru_cache
import sys
from numpy.polynomial import Polynomial as Poly
from quantum.electron_current.collision_light.readout import HARTREE_EV
from .hydride_occupation import (
    experimental_limit,
    GAP_LOW,
    GAP_HIGH,
    WAVENUMBERS_PER_HARTREE,
)
from .pair_occupation_detector import extrema, compatible
from .parallel_reductions import parents
from .science import evidence, verdict


def change_variable(poly, lo, hi):
    # Homogeneous quadratic substitution in x=U/(1+U), valid even at U=-1.
    if poly.degree() > 2:
        raise ValueError("Expected a quadratic detector form")
    u = Poly([lo, hi - lo])
    return sum(c * u**j * (1 + u) ** (2 - j) for j, c in enumerate(poly.coef))


@lru_cache(maxsize=None)
def costs(energy, extra):
    d = -0.375
    total = -0.5 + energy / HARTREE_EV
    lim = experimental_limit(extra)
    u = lim["upper_hartree"]
    positive_shift = lim["allowed_shift_cm"] / WAVENUMBERS_PER_HARTREE
    alpha = u / (d + 0.5 + GAP_LOW - positive_shift)
    slower = alpha * (d - total)
    values = {
        "storage": (0.0, u),
        "slower": (0.0, slower),
        "mixed_energy_envelope": (min(0.0, slower), max(u, slower)),
    }
    negative_shift = (
        6082.99 + 2 * 0.15 - (6083.06447 - 2 * 0.00068) + extra
    ) / WAVENUMBERS_PER_HARTREE
    for level, epsilon in [("n2", -0.125), ("n3", -0.5 + 4 / 9), ("ionization", 0.0)]:
        g2 = (
            negative_shift
            * (epsilon + 0.5 + GAP_HIGH + negative_shift)
            / lim["bare_overlap_lower"] ** 2
        )
        values["return_" + level] = (0.0, g2 / (total - epsilon))
    return values


def compare(panels, law, extra):
    shared = []
    ratios = []
    scores = {}
    mixed = law == "mixed_energy_envelope"
    for panel in panels:
        curves = {}
        required = []
        pair = []
        u = costs(panel["energy"], extra)[law]
        for r in panel["rows"]:
            n, d = [change_variable(Poly(r[k]), *u) for k in ("num", "den")]
            lo, hi = r["band"]
            conditions = [n - lo * d, hi * d - n]
            if r["reference"] is not None and lo <= r["reference"] <= hi:
                required.extend(conditions)
            if r["channel"] == "s_over_p" and r["angle"] in (30, 90):
                curves[r["angle"]] = (n, d)
                pair.extend(conditions)
        out = dict(
            effective_U_endpoints=u,
            priority_compatible=compatible(required),
            ratio_compatible=compatible(pair) if pair else None,
        )
        if curves:
            n1, d1 = curves[30]
            n2, d2 = curves[90]
            out["shape"] = extrema(n2 * d1, d2 * n1)
        scores[f"{panel['model']}@{panel['energy']:g}"] = out
        shared.extend(required)
        ratios.extend(pair)
    return dict(
        panels=scores,
        shared_priority=None if mixed else compatible(shared),
        shared_ratios=None if mixed or not ratios else compatible(ratios),
    )


if __name__ == "__main__":
    scope = sys.argv[1]
    packets, hashes = parents("hydrogen-pair-occupation-detector")
    panels = [f["pair-occupation-detector.json"] for _, f in packets]
    all_panels = {(m, 54.4) for m in ("34", "36", "angular", "radial")} | {
        (m, e) for m in ("34", "36") for e in (16.5, 30.0, 50.0, 54.0, 100.0)
    }
    group = (
        all_panels
        if scope == "all"
        else {(m, e) for m, e in all_panels if e == 54.4 and scope in ("williams", m)}
    )
    if not group or {(p["model"], p["energy"]) for p in panels} != group:
        raise ValueError("Incomplete ground transfer evidence")
    scores = {
        str(extra): {k: compare(panels, k, extra) for k in costs(54.4, extra)}
        for extra in (0.0, 1.0, 10.0)
    }
    evidence("ground-transfer", dict(scope=scope, scores=scores, inputs=hashes))
    verdict("diagnostic")
