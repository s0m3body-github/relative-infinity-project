"""Printed J=0..4 and independently solved J=5..16 on the coupled-exit detector."""

import json
from pathlib import Path
import sys
from .campaign import BASES
from .exit_campaign import Field, GRIDS, groups, restore
from .science import evidence, verdict
from . import williams_reduction as audit
from quantum.electron_current.collision_light import readout
from quantum.electron_current.collision_light.response.angular_exchange import primary
from quantum.electron_current.collision_light.response.distorted_return import (
    band_phase,
    model,
    partial_waves,
)
from quantum.electron_current.collision_light.response.separated_pair import material
from quantum.electron_current.collision_light.response.spectral_target import reduce


def run(n):
    mesh, orders = GRIDS["primary"]
    field = Field("primary", mesh=mesh, orders=orders)
    _, e = restore(groups()[f"n{n}-e54.4"], field)
    fit = json.loads(
        (Path(__file__).parent / "datasets/coupled-exit-fit.json").read_bytes()
    )["fit"]
    g = fit["primary"]["strength"]
    result = audit_field(n, e, field, g)
    evidence("wave-controls", result)
    verdict(
        "pass" if all(r["all_inside"] for r in result["scores"].values()) else "gap"
    )


def audit_field(n, e, field, g):
    cfg, direct, data = reduce.load(n, 40, e, field.source(n, e))

    def propagate():
        ss = field.sectors(n, direct, data)
        blocks, flux = material.outgoing(ss, direct, g, model.SCALE)
        if flux > 2e-6:
            raise ArithmeticError("Open-channel flux error")
        return reduce.low_columns(data, direct, cfg, blocks)

    before = propagate()
    printed = partial_waves.substitutions(n, before, (10, 20, 100))
    packets = audit.solver_packets(n)
    for j in audit.SECTORS:
        row = data["partials"][str(e)][str(j)]
        row["open"] = audit.corrected_columns(
            row["open"], packets[j][0]["direct_minus_archive"]
        )
    after = propagate()

    def readings(cols):
        return dict(
            **audit.reading(cols), two_s_20=readout.intensities(cols, e, 20)["two_s"]
        )

    bounds = audit.mixed_solver_ranges(before, after, detector=readings)
    measure = next(r for r in primary.points("summed") if r.angle == 100)
    twenty = next(
        r
        for r in primary.points("orbitals")
        if r.angle == 20 and r.label == "2s method 2"
    )
    observed = dict(
        summed=(measure.observed, measure.two_sd, measure.reference),
        s_over_p=band_phase.ratio_rows()[100],
        two_s_20=(twenty.observed, twenty.two_sd, twenty.reference),
    )
    scores = {}
    archived, direct_readout = readings(before), readings(after)
    for key, (obs, width, ref) in observed.items():
        lo, hi = bounds[key]
        scores[key] = dict(
            archived=archived[key],
            direct=direct_readout[key],
            mixed_range=[lo, hi],
            observed=obs,
            printed_two_sd=width,
            standard=ref,
            archived_residual=archived[key] - obs,
            standard_residual=ref - obs,
            any_possible=hi >= obs - width and lo <= obs + width,
            all_inside=obs - width <= lo and hi <= obs + width,
        )
    return dict(
        orbitals=n,
        strength=g,
        solver_choices=2 ** len(audit.SECTORS),
        solver_inputs=[packets[j][1] for j in audit.SECTORS],
        scores=scores,
        printed=printed,
    )


if __name__ == "__main__":
    run(BASES[sys.argv[1]])
