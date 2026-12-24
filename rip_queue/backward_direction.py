"""Reversing the odd low-wave transfer tests backward interference at the same normalization."""

import sys
import numpy as np
from .backward_comparison import circle_gate, curves, inequalities, intervals, masks
from .backward_exchange import build_response, load_inputs
from .backward_population import study
from .parallel_reductions import parents
from .science import evidence, verdict


def build(model, energy):
    packet, means, rows, strength, flux, inputs = load_inputs(model, energy)
    if (
        flux > 2e-6
        or len(rows) != {16.5: 37, 50: 28, 54: 14, 54.4: 69, 100: 25}[energy]
    ):
        raise ValueError("Incomplete collision or detector")
    options = dict(
        donors=("ground", "singlet-ground"), windows=("J0-1",), reverse_odd=True
    )
    marked = build_response(packet, energy, means, rows, **options)
    coherent = build_response(
        packet,
        energy,
        [1.0, 0.0] * 4,
        [dict(r, frozen=r["original"]) for r in rows],
        **options,
    )
    evidence(
        "opposite-exchange",
        dict(
            model=model,
            energy=energy,
            inputs=inputs,
            strength=strength,
            marked_means=means,
            row_order=[[r["angle"], r["channel"], r["panel"]] for r in rows],
            endpoints=[c["coefficients"] for c in (coherent, marked)],
            maximum_flux_defect=max(
                c["worst_exchange_flux_defect"] for c in (coherent, marked)
            ),
            maximum_direct_difference=max(
                c["worst_direct_detector_difference"] for c in (coherent, marked)
            ),
        ),
    )
    verdict("diagnostic")


def compare():
    packets, hashes = parents(
        (
            "hydrogen-backward-exchange",
            "hydrogen-backward-coherent",
            "hydrogen-backward-direction",
        ),
        revision_group=lambda p: next(k for k in ("atom", "target", "model") if k in p),
    )
    both = {}
    for params, files in packets:
        key = next(k for k in ("atom", "target", "model") if k in params)
        model = params[key], float(params["energy"])
        data = files[
            "opposite-exchange.json" if key == "atom" else "backward-exchange.json"
        ]
        if model != (data["model"], data["energy"]):
            raise ValueError("Wrong detector in directional comparison")
        both.setdefault(model, {})[key] = data
    if len(both) != 12 or any(
        set(p) != {"atom", "target", "model"} for p in both.values()
    ):
        raise ValueError(
            "Expected three signed preparations for all twelve target and energy panels"
        )
    variants = {}
    for fraction in (0.5, 1.0):
        pairs = {}
        for key, p in both.items():
            opposite = p["atom"]
            pairs[key] = {}
            for i, kind in enumerate(("target", "model")):
                original = p[kind]
                if (
                    original["inputs"] != opposite["inputs"]
                    or original["original_strength"] != opposite["strength"]
                    or (i and original["means"] != opposite["marked_means"])
                    or [
                        [r["angle"], r["channel"], r["panel"]] for r in original["rows"]
                    ]
                    != opposite["row_order"]
                ):
                    raise ValueError(
                        "Changed normalization, phases or order of detector rows"
                    )
                # Each endpoint stores unnormalized numerator and denominator harmonics.
                mix = {
                    fam: (
                        (1 - fraction) * np.array(original["coefficients"][fam])
                        + fraction * np.array(c)
                    ).tolist()
                    for fam, c in opposite["endpoints"][i].items()
                }
                pairs[key][i] = dict(original, coefficients=mix)
        prob = study(pairs)
        for fam, v in prob["variants"].items():
            fixed = []
            for m in ("34", "36", "radial", "angular"):
                r = pairs[m, 54.4][1]
                cut = inequalities(curves(r, fam, True), intervals(r["rows"]))
                fixed.append(cut[masks(r["rows"])["protected_and_four"]].reshape(-1, 5))
            v["phase_probability_one_on_williams"] = circle_gate(np.vstack(fixed))
            v["opposite_sign_probability"] = fraction
            variants[f"{fam}/{fraction:g}"] = v
    evidence(
        "backward-direction",
        dict(inputs=hashes, measurements=prob["measurements"], variants=variants),
    )
    verdict("diagnostic")


if __name__ == "__main__":
    if sys.argv[1] == "compare":
        compare()
    else:
        build(sys.argv[1], float(sys.argv[2]))
