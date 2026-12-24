"""Repeat the cross-energy phase bound with independently computed 54.4 eV incident waves."""

from fractions import Fraction as F
import sys
from .orbital_phases import certificate, measured_panel
from .parallel_reductions import incident_waves, parents, replace_incident
from .science import evidence, verdict, williams_inputs


def transfer(grid, n, through):
    from quantum.electron_current.collision_light.response.distorted_return import model
    from quantum.electron_current.collision_light.response.spectral_target import reduce
    from quantum.electron_current.collision_light.response.separated_pair import (
        material,
    )

    def revision_group(p):
        if "j" in p:
            return ("incident", p["j"] > 16)
        return tuple(sorted(p))

    packets, hashes = parents(
        (
            "hex-incident",
            "hydrogen-phase-bands",
            "hydrogen-orbital-phases",
            "hydrogen-paired-phases",
        ),
        revision_group=revision_group,
    )
    waves, sign = incident_waves(
        [row for row in packets if "j" in row[0]], grid, through
    )
    controls = {tuple(sorted(p.items())): v for p, v in packets if "j" not in p}

    def control(**p):
        return controls[tuple(sorted(p.items()))]

    anchor = control(model=str(n))["orbital-phases.json"]
    reserved = control(target=str(n), energy="50")["energy-bands.json"]["rows"]
    fit = control(group="archived")["joint-orbital-phases.json"]
    if len(controls) != 3 or len(reserved) != 28:
        raise ValueError("Missing or mixed calibration panels")
    keep = {
        (r["angle"], r["label"])
        for i in anchor["results"]["with_protected"]["rows"]
        for r in [anchor["rows"][i]]
    }
    point = [F(1), *map(F, fit["results"]["with_protected"]["separate"]["point"])]
    cfg, direct, data = williams_inputs(n)
    optical = model.FIELDS["channel"]
    g = model.load_fit(optical)["primary"]["strength"]

    def propagate():
        sectors = optical.sectors(n, direct, data)
        blocks, defect = material.outgoing(sectors, direct, g, model.SCALE)
        return reduce.low_columns(data, direct, cfg, blocks), defect

    packet, _ = propagate()
    baseline = measured_panel(packet)
    if len(baseline) != 69 or any(
        abs(r["original"] - a["original"]) > 1e-10
        or (r["label"], r["angle"]) != (a["label"], a["angle"])
        for r, a in zip(baseline, anchor["rows"], strict=True)
    ):
        raise ArithmeticError("The original fixed 100 eV optical preparation differs")
    output = {}
    previous = -1
    for limit in [24, *([32] if through == 32 else [])]:
        replace_incident(
            data["partials"]["54.4"],
            data["visible"],
            packet["target"]["energies"],
            direct["ki"],
            waves,
            range(previous + 1, limit + 1),
            sign,
        )
        previous = limit
        packet, defect = propagate()
        rows = measured_panel(packet)
        constraints = []
        predictions = []
        for r in rows:
            margins = [
                sum(q * z for q, z in zip(c, point, strict=True)) for c in r["cuts"]
            ]
            w = F(str(r["width"]))
            denominator = sum(margins) / (2 * w)
            residual = margins[0] / denominator - w
            predictions.append(
                dict(
                    angle=r["angle"],
                    label=r["label"],
                    observed=r["observed"],
                    width=r["width"],
                    standard=r["reference"],
                    identity=r["original"],
                    frozen_prediction=r["observed"] + float(residual),
                    signed_residual=float(residual),
                )
            )
            if (r["angle"], r["label"]) in keep:
                constraints.extend(
                    ([54.4, r["angle"], r["label"], side], c)
                    for side, c in zip(("lower", "upper"), r["cuts"], strict=True)
                )
        bounds = {}
        for choice in ("nominal", "wide"):
            cuts = list(constraints)
            for r in reserved:
                c, *v = map(F, r["coefficients"])
                lo, hi = map(F, r["intervals"][choice])
                cuts.extend(
                    (
                        ([50, r["angle"], "excitation", "lower"], [c - lo, *v]),
                        (
                            [50, r["angle"], "excitation", "upper"],
                            [hi - c, *(-x for x in v)],
                        ),
                    )
                )
            out = certificate([row for _, row in cuts])
            if out["decision"] == "excluded":
                out["separating_readings"] = [cuts[int(i)][0] for i in out["weights"]]
            bounds[choice] = out
        output[str(limit)] = dict(
            readings=predictions,
            hybrid_flux_defect=defect,
            frozen_passes=sum(
                abs(r["signed_residual"]) <= r["width"] for r in predictions
            ),
            bounds=bounds,
        )
    return dict(
        grid=grid,
        target=n,
        through=through,
        original_optical_strength=g,
        original_protected_Williams_count=len(keep),
        elastic_sign=sign,
        results=output,
        inputs=hashes,
    )


def compare():
    packets, hashes = parents("hydrogen-incident-phases")
    grids = {"base": 32, "radial": 32, "angular": 24, "joint": 24}
    table = {}
    for p, files in packets:
        r = files["incident-phases.json"]
        n, g = p["target"], p["grid"]
        if str(r["target"]) != n or r["grid"] != g or r["through"] != grids[g]:
            raise ValueError("Mixed target or grid")
        table[n, g] = {
            j: dict(
                decisions={s: b["decision"] for s, b in v["bounds"].items()},
                hybrid_flux_defect=v["hybrid_flux_defect"],
                frozen_Williams_passes=v["frozen_passes"],
            )
            for j, v in r["results"].items()
        }
    if set(table) != {(n, g) for n in ("34", "36") for g in grids}:
        raise ValueError("Incomplete independent incident-wave comparison")
    return dict(
        inputs=hashes,
        grids=[
            dict(target=n, grid=g, cutoffs=v) for (n, g), v in sorted(table.items())
        ],
    )


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        evidence("incident-phase-comparison", compare())
    else:
        evidence(
            "incident-phases", transfer(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]))
        )
    verdict("diagnostic")
