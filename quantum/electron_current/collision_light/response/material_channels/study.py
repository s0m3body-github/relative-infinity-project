"""Replay the electron, photon and resolved-material records with fixed input strengths."""

import argparse
from functools import cache
import json
from math import fsum, sqrt
from pathlib import Path
from ... import readout
from .. import experiment, mixture
from ..angular_exchange import heldout, primary
from ..channel_transfer import study as controls
from . import measurements, model, n3


def check_state_space(count):
    d = model.material(count)
    differences = []
    total = []
    original = []
    projected = 0.0
    for e, blocks in d["partials"].items():
        for row in blocks.values():
            total.append(row["defect"])
            original.append(row["original_column_difference"])
            b, u = model.split(d, row)
            for s in (2, 3):
                B = fsum(abs(complex(*v[s])) ** 2 for v in b)
                H = fsum(abs(complex(*v[s])) ** 2 for v in u)
                missing = 1 - abs(complex(*row["open"][0][s])) ** 2 - B
                differences.append(abs(sqrt(max(0.0, missing)) - sqrt(H)))
                cov = model.covector(d, u, [complex(*r[s]) for r in u], "uniform")
                projected = max(projected, fsum(abs(v) ** 2 for v in cov))
    return dict(
        max_flux_error=max(total),
        max_old_column_difference=max(original),
        max_explicit_inferred_norm_difference=max(differences),
        max_scalar_projection_norm_squared=projected,
    )


def trial(count, kind, g):
    run = model.wave_model(count, kind, g)
    path = experiment.COLUMNS / f"target{count}.json"

    @cache
    def predict(e, a):
        return readout.intensities(run, e, a)

    basic = controls.audit(run, path)
    fifty = []
    for r in heldout.observations():
        v = predict(50, r["angle_deg"])["excitation"]
        fifty.append(
            dict(
                angle=r["angle_deg"],
                observed=r["observed"],
                finite=v,
                reference=r["standard"],
                finite_bars=mixture.signed_error(v, r),
                reference_bars=mixture.signed_error(r["standard"], r),
            )
        )
    orig = {}
    for name in ("summed", "orbitals", "photon"):
        out = []
        for r in primary.points(name):
            v = predict(54.4, r.angle)[r.channel]
            out.append(
                dict(
                    angle=r.angle,
                    label=r.label,
                    observed=r.observed,
                    printed_width=r.two_sd,
                    finite=v,
                    reference=r.reference,
                    finite_printed_widths=(v - r.observed) / r.two_sd,
                    standard_printed_widths=(r.reference - r.observed) / r.two_sd,
                )
            )
        orig[name] = out
    differential = measurements.report(kind, count, g)
    total = measurements.report(kind, count, g, total=True)
    joined = differential["comparison"]["points"] + total["comparison"]["points"]
    shared = {}
    for key in ("hajduch", "standard", "ccc"):
        values = [p[key] for p in joined]
        rows = [
            dict(
                observed=p["observed"],
                lower=p["observed_lower"],
                upper=p["observed_upper"],
            )
            for p in joined
        ]
        shared[key] = {b: measurements.shared_scale(values, rows, b) for b in (1, 2)}
    totals1 = n3.totals(count, kind, g, 144)
    totals2 = n3.totals(count, kind, g)
    return dict(
        count=count,
        kind=kind,
        g=g,
        controls=basic,
        mixture50=fifty,
        williams1981=orig,
        n3_angles=differential,
        n3_totals=total,
        n3_common_scale=shared,
        n3_max_quadrature_difference=max(
            abs(totals1[k] - totals2[k]) for k in ("3s", "3p", "3d")
        ),
    )


def result(count):
    trials = {}
    for kind in (
        "raw",
        "uniform",
        "unpropagated",
        "ceiling",
        "full",
        "coulomb",
        "orbital-coulomb",
    ):
        g = measurements.calibration(count, kind)
        trials[kind + "_joint"] = trial(count, kind, g)
        if kind in model.SCALARS:
            try:
                strength = measurements.calibration(count, kind, "historical")
            except ValueError:
                continue
            trials[kind + "_historical"] = trial(count, kind, strength)
    if count == 36:
        for kind in ("uniform", "coulomb"):
            trials[kind + "_at34"] = trial(
                count, kind, measurements.calibration(34, kind)
            )
    return dict(collision_checks=check_state_space(count), trials=trials)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    args.output.write_text(
        json.dumps(result(args.count), indent=2, allow_nan=False) + "\n"
    )
