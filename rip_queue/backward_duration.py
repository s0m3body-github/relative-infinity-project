"""How rapidly must the phase-event probability change between the two beam energies?"""

from math import asin, sqrt
import numpy as np
from .backward_comparison import (
    GRID,
    curves,
    half_cell_error,
    inequalities,
    intervals,
    masks,
)
from .backward_population import probability_intervals


def probability_enclosure(pairs, energy, models, family, wide=False):
    endpoint_cuts = [[], []]
    for model in models:
        p = pairs[model, energy]
        left, right = p[0], p[1]
        if (
            left["inputs"] != right["inputs"]
            or left["original_strength"] != right["original_strength"]
            or left["means"] != [1.0, 0.0] * 4
        ):
            raise ValueError(
                "Phase endpoints must have the same incident column and optical calibration"
            )
        for a, b in zip(left["rows"], right["rows"], strict=True):
            if any(
                a[k] != b[k]
                for k in ("angle", "channel", "panel", "data", "bars", "reference")
            ):
                raise ValueError(
                    "Mismatch in signed measurement between the two preparations"
                )
        rows = right["rows"]
        selected = (
            masks(rows)["protected_and_four"]
            if energy == 54.4
            else np.ones(len(rows), dtype=bool)
        )
        bounds = intervals(rows, wide)
        for i in (0, 1):
            c = inequalities(curves(p[i], family, True), bounds)[selected].reshape(
                -1, 5
            )
            endpoint_cuts[i].append(c)
    allcuts = [np.vstack(part) for part in endpoint_cuts]
    ls, hs, valid = probability_intervals(*(c @ GRID for c in allcuts))
    lo, hi, possible = probability_intervals(
        *(c @ GRID + half_cell_error(c)[:, None] for c in allcuts)
    )

    def projection(low, high, mask):
        return [float(min(low[mask])), float(max(high[mask]))] if np.any(mask) else None

    return dict(
        sampled_projection=projection(ls, hs, valid),
        outer_projection=projection(lo, hi, possible),
        possible_strength_cells=int(sum(possible)),
        grid_witness_cells=int(sum(valid)),
    )


def clock_bound(at50, at54):
    if not all(0 <= lo <= hi <= 1 for lo, hi in (at50, at54)):
        raise ValueError("The phase-event probability must lie in [0,1]")
    # arcsin(sqrt(w)) is the folded oscillator phase in [0,pi/2]. Folding
    # cannot increase a phase separation, even across a turning point.
    low, high = max(at50[0], at54[0]), min(at50[1], at54[1])
    slip = max(0.0, asin(sqrt(low)) - asin(sqrt(high)))
    fractional_time_change = sqrt(54.4 / 50) - 1
    from quantum.electron_current.collision_light.readout import HARTREE_EV

    k = sqrt(2 * 54.4 / HARTREE_EV)
    omega = (
        3 / 8
    )  # Stated clock hypothesis in atomic units, angular rate = E(2)-E(1), hbar=1.
    return dict(
        required_probability_rise=max(0.0, at54[0] - at50[1]),
        constant_rate_excluded=at54[0] > at50[1],
        minimum_phase_slip_rad=slip,
        relative_increase_in_duration_at_50=fractional_time_change,
        minimum_phase_at_54_rad=slip / fractional_time_change,
        minimum_path_bohr_at_hydrogen_gap=slip * k / (fractional_time_change * omega),
    )


def run():
    from .parallel_reductions import parents
    from .science import evidence, verdict

    packets, hashes = parents(
        ("hydrogen-backward-exchange", "hydrogen-backward-coherent"),
        revision_group=lambda p: "target" in p,
    )
    pairs = {}
    for p, files in packets:
        key = (p.get("model", p.get("target")), float(p["energy"]))
        data = files["backward-exchange.json"]
        if key != (data["model"], data["energy"]):
            raise ValueError("Wrong detector")
        pairs.setdefault(key, {})[int("model" in p)] = data
    archived = ("34", "36")
    all_atoms = (*archived, "radial", "angular")
    if set(pairs) != (
        {(m, 54.4) for m in all_atoms} | {(m, 50.0) for m in archived}
    ) or any(set(p) != {0, 1} for p in pairs.values()):
        raise ValueError("Missing or repeated phase endpoints")
    output = {}
    for family in ("ground/J0-1", "singlet-ground/J0-1"):
        high = {
            tag: probability_enclosure(pairs, 54.4, models, family)
            for tag, models in (("archived", archived), ("all_four", all_atoms))
        }
        low = {
            tag: probability_enclosure(pairs, 50.0, archived, family, wide)
            for tag, wide in (("nominal", False), ("wide", True))
        }
        bounds = {
            h + "_" + l: clock_bound(q["outer_projection"], p["outer_projection"])
            for h, p in high.items()
            for l, q in low.items()
            if p["outer_projection"] and q["outer_projection"]
        }
        output[family] = dict(williams=high, reserved_50=low, clock_bounds=bounds)
    evidence("backward-duration", dict(inputs=hashes, results=output))
    verdict("diagnostic")


if __name__ == "__main__":
    run()
