"""Enclose all reciprocal strengths that can reach the original 45 excitation or ratio bands."""

import argparse
from itertools import combinations
from math import sqrt
from pathlib import Path
import numpy as np

from .. import original
from ..angular_exchange import heldout, primary
from ..material_channels import calibration, certificate
from ... import generate, readout
from . import intervals, reduce


def settings(energy, low):
    if energy == 50:
        for r in heldout.observations():
            yield r["angle_deg"], r["wide_low"], r["wide_high"], r["standard"], {}
    elif energy == 54.4:
        for r in primary.points("summed"):
            yield r.angle, r.observed - r.two_sd, r.observed + r.two_sd, r.reference, {}
    else:
        for a, b in original.published():
            if float(a["energy_eV"]) != energy:
                continue
            angle = int(a["angle_deg"])
            elastic = readout.intensities(low, energy, angle)["elastic"]
            lower, upper = intervals.excitation_from_ratio(
                elastic, float(a["weighted"]), 3 * float(a["weighted_error"])
            )
            # Transform the published ratio with the same numerator for this diagnostic comparison.
            reference = float(b["cco"])
            yield angle, lower, upper, elastic / reference, dict(
                published_ratio=dict(
                    elastic=elastic,
                    observed=float(a["weighted"]),
                    quoted_error=float(a["weighted_error"]),
                    reference=reference,
                )
            )


def enclose(energy, centres, edges, work, fitted):
    cfg, direct, data = reduce.load(34, 40, energy, work)
    blocks, _ = reduce.outgoing(data, direct, "raw", 0)
    low = reduce.low_columns(data, direct, cfg, blocks)
    bands = list(settings(energy, low))
    obs = [dict(angle_deg=a) for a, *_ in bands]
    evaluate, lip = calibration.coulomb_curves(
        data, low, obs, energy=energy, calibrate=False
    )
    roots = np.sqrt(np.maximum(0, [evaluate(g) for g in centres]))
    predictions = {"raw": evaluate(0), "calibrated": evaluate(fitted)}
    result = []
    for i, (angle, lo, hi, reference, details) in enumerate(bands):
        low_edge, high_edge = sqrt(max(0, lo)), sqrt(hi)
        margin = float(lip[i]) / len(centres) + 1e-10
        x = roots[:, i]
        outer = (x + margin >= low_edge) & (x - margin <= high_edge)
        inner = (x >= low_edge) & (x <= high_edge)
        guaranteed = (x - margin >= low_edge) & (x + margin <= high_edge)
        result.append(
            (
                dict(
                    energy=energy,
                    angle=angle,
                    **details,
                    excitation_window=[lo, hi],
                    excitation_range=[
                        float(max(0, np.min(x) - margin) ** 2),
                        float((np.max(x) + margin) ** 2),
                    ],
                    predictions={k: float(v[i]) for k, v in predictions.items()},
                    reference=reference,
                    reference_inside=lo <= reference <= hi,
                    amplitude_lipschitz=float(lip[i]),
                    outer_strengths=certificate.runs(outer, edges),
                    guaranteed_strengths=certificate.runs(guaranteed, edges),
                ),
                outer,
                inner,
            )
        )
    return result


def summarize(group, centres, edges):
    mask = np.logical_and.reduce([item[1] for item in group])
    inner = np.logical_and.reduce([item[2] for item in group])
    good = centres[inner]
    singles = [(a["energy"], a["angle"]) for a, outer, _ in group if not np.any(outer)]
    pairs = []
    for (a, ma, _), (b, mb, _) in combinations(group, 2):
        if not (
            a["reference_inside"]
            and b["reference_inside"]
            and np.any(ma)
            and np.any(mb)
        ):
            continue
        if not np.any(ma & mb) and not intervals.intersection(
            a["outer_strengths"], b["outer_strengths"]
        ):
            pairs.append([[a["energy"], a["angle"]], [b["energy"], b["angle"]]])
    return dict(
        outer_strengths=certificate.runs(mask, edges),
        accepted_midpoints=len(good),
        midpoint_witness=float(good[len(good) // 2]) if len(good) else None,
        single_exclusions=singles,
        disjoint_reference_passing_pairs=pairs,
    )


def run(work, cells):
    if cells < 1:
        raise ValueError("The strength interval needs at least one cell")
    edges = np.linspace(-1, 1, cells + 1)
    centres = (edges[1:] + edges[:-1]) / 2
    fit = readout.archive(reduce.DATA / "training-envelope.json")
    groups = {
        e: enclose(e, centres, edges, work, fit["nominal"])
        for e in (50.0, 54.4, 100.0, 200.0)
    }
    all_rows = [r for group in groups.values() for r in group]
    envelope_scores = {}
    for name, q in fit["boxes"].items():
        allowed = q["outer_strengths"]
        summary = []
        for r, _, _ in all_rows:
            possible = intervals.intersection(allowed, r["outer_strengths"])
            covered = all(
                any(c <= a and b <= d for c, d in r["guaranteed_strengths"])
                for a, b in allowed
            )
            summary.append(
                dict(
                    energy=r["energy"],
                    angle=r["angle"],
                    status=(
                        "all enclosed fits pass"
                        if covered
                        else (
                            "all enclosed fits miss"
                            if not possible
                            else "input enclosure undecided"
                        )
                    ),
                )
            )
        envelope_scores[name] = summary
    paired = [
        r
        for r in all_rows
        if (r[0]["energy"], r[0]["angle"]) in ((50.0, 67), (54.4, 100))
    ]
    return dict(
        cells=cells,
        strength_range=[-1, 1],
        roundoff_pad=1e-10,
        calibrated_fit_sensitivity=envelope_scores,
        settings=[r for r, _, _ in all_rows],
        groups={
            **{str(e): summarize(g, centres, edges) for e, g in groups.items()},
            "six_ratios": summarize(groups[100.0] + groups[200.0], centres, edges),
            "original_pair": summarize(paired, centres, edges),
            "all_reference_passing": summarize(
                [r for r in all_rows if r[0]["reference_inside"]], centres, edges
            ),
            "all": summarize(all_rows, centres, edges),
        },
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cells", type=int, default=8192)
    p.add_argument("--work", type=Path, default=reduce.WORK)
    p.add_argument("--out", type=Path, default=reduce.DATA / "strength-bounds.json")
    a = p.parse_args()
    generate.save_json(a.out, run(a.work, a.cells))
