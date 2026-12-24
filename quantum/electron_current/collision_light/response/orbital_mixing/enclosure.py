"""Outer strength intervals for the Williams sum and ratio and the independent 50 eV count."""

import argparse
import json
from math import sqrt
import numpy as np
from ..angular_exchange import heldout, primary
from ..material_channels import certificate, model, measurements
from ... import readout
from .contact import DATA
from .spectrum import AngularResponse


def panels(count, kind, n=8192):
    fifty = next(q for q in heldout.observations() if q["angle_deg"] == 67)
    point = next(q for q in primary.points("summed") if q.angle == 100)
    ratio = next(
        q
        for q in measurements.williams_ratios("s-over-p")["comparison"]["points"]
        if q["setting"] == "100 deg"
    )
    sets = [
        (50.0, 67, fifty["wide_low"], fifty["wide_high"]),
        (54.4, 100, point.observed - point.two_sd, point.observed + point.two_sd),
    ]
    edges = np.linspace(-1.0, 1.0, n + 1)
    centres = (edges[1:] + edges[:-1]) / 2
    outer, accepted, details = {}, {}, {}
    evaluators = {}
    for energy, angle, lower, upper in sets:
        fn = AngularResponse(count, energy, [angle], kind)
        evaluators[energy] = fn
        values = np.sqrt([fn.intensities(g)[0] for g in centres])
        uncertainty = fn.norm_bounds[0] / n + 1e-10
        hi = values + uncertainty
        lo = np.maximum(0.0, values - uncertainty)
        name = f"sum{energy:g}"
        outer[name] = (lo[:, 2] <= sqrt(upper)) & (hi[:, 2] >= sqrt(lower))
        accepted[name] = (values[:, 2] <= sqrt(upper)) & (values[:, 2] >= sqrt(lower))
        details[name] = dict(
            angle=angle, window=[lower, upper], slopes=fn.norm_bounds[0].tolist()
        )
        # Exercise the spectral reduction against the full detector including projectile speed and both spins.
        for strength in (-0.77, measurements.calibration(count, kind), 0.31):
            full = readout.intensities(
                model.wave_model(count, kind, strength), energy, angle
            )
            np.testing.assert_allclose(
                fn.intensities(strength)[0],
                [full["two_s"], full["two_p"], full["excitation"]],
                rtol=3e-12,
                atol=2e-13,
            )
        if energy == 54.4:
            lower, upper = [
                ratio["observed"] + s * 2 * ratio["observed_se"] for s in (-1, 1)
            ]
            outer["ratio"] = (lo[:, 0] <= sqrt(upper) * hi[:, 1]) & (
                hi[:, 0] >= sqrt(lower) * lo[:, 1]
            )
            accepted["ratio"] = (values[:, 0] <= sqrt(upper) * values[:, 1]) & (
                values[:, 0] >= sqrt(lower) * values[:, 1]
            )
            details["ratio"] = dict(angle=angle, window=[lower, upper])
    out = {}
    for keys in (
        ("sum50",),
        ("sum54.4",),
        ("ratio",),
        ("sum54.4", "ratio"),
        ("sum50", "sum54.4"),
        ("sum50", "sum54.4", "ratio"),
    ):
        mask = np.logical_and.reduce([outer[k] for k in keys])
        actual = np.logical_and.reduce([accepted[k] for k in keys])
        points = centres[actual]
        out[" & ".join(keys)] = dict(
            outer=certificate.runs(mask, edges),
            accepted_midpoints=len(points),
            witness=float(points[len(points) // 2]) if len(points) else None,
        )
    key = "sum50 & sum54.4 & ratio"
    refine = []
    remaining = out[key]["outer"]
    step = 2 / n
    for level in range(4):
        if not remaining or out[key]["witness"] is not None:
            break
        step /= 8
        retained = []
        witness = None
        for left, right in remaining:
            grid = np.linspace(left, right, round((right - left) / step) + 1)
            mid = (grid[1:] + grid[:-1]) / 2
            possible = np.ones(len(mid), dtype=bool)
            actual = possible.copy()
            for energy, fn in evaluators.items():
                values = np.sqrt([fn.intensities(g)[0] for g in mid])
                pad = fn.norm_bounds[0] * step / 2 + 1e-10
                lo = np.maximum(0.0, values - pad)
                hi = values + pad
                low, high = map(sqrt, details[f"sum{energy:g}"]["window"])
                possible &= (lo[:, 2] <= high) & (hi[:, 2] >= low)
                actual &= (values[:, 2] <= high) & (values[:, 2] >= low)
                if energy == 54.4:
                    low, high = map(sqrt, details["ratio"]["window"])
                    possible &= (lo[:, 0] <= high * hi[:, 1]) & (
                        hi[:, 0] >= low * lo[:, 1]
                    )
                    actual &= (values[:, 0] <= high * values[:, 1]) & (
                        values[:, 0] >= low * values[:, 1]
                    )
            retained.extend(certificate.runs(possible, grid))
            if actual.any():
                witness = float(mid[actual][0])
        remaining = retained
        refine.append(dict(step=step, outer=retained, witness=witness))
        if witness is not None:
            break
    model.wave_model.cache_clear()
    return dict(
        cells=n,
        settings=details,
        intervals=out,
        joint_refinement=refine,
        final_joint_outer=remaining,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("count", type=int)
    a = p.parse_args()
    (DATA / f"strengths{a.count}.json").write_text(
        json.dumps(
            {k: panels(a.count, k) for k in model.DIPOLE_CONTACTS},
            indent=2,
            allow_nan=False,
        )
        + "\n"
    )
