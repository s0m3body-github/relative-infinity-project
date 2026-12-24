"""Recover signed two-encounter detector endpoints and their admissible probability bands."""

import numpy as np

from quantum.electron_current.collision_light.response.distorted_return import (
    backward_exchange,
    encounter_spectrum,
)
from .backward_comparison import intervals, masks
from .parallel_reductions import parents
from .science import evidence, verdict

DONORS = ("ground", "singlet-ground")
PANELS = {f"{m}@{e}" for m in ("34", "36") for e in (16.5, 50, 54, 54.4, 100)} | {
    "radial@54.4",
    "angular@54.4",
}


def selections(rows, energy):
    lo, hi = intervals(rows)
    standard = np.array(
        [r["reference"] if r["reference"] is not None else np.nan for r in rows]
    )
    ref = (lo <= standard) & (standard <= hi)
    bare = np.array([r["original"] for r in rows])
    joint = ref & (lo <= bare) & (bare <= hi)
    protected = masks(rows)["protected_and_four"] if energy == 54.4 else joint
    if energy == 50 and not all(joint):
        raise ValueError("Lost a measured original or reference 50 eV control")
    return dict(all=np.ones(len(rows), dtype=bool), reference=ref, protected=protected)


def make(packets, hashes):
    (report,) = [
        f["backward-direction.json"]
        for _, f in packets
        if "backward-direction.json" in f
    ]
    directions = {i: sha for i, sha in hashes.items() if i in report["inputs"]}
    if len(directions) != 12 or any(
        report["inputs"][i] != sha for i, sha in directions.items()
    ):
        raise ValueError(
            "The signed Williams fit and the directional packets have different parents"
        )
    result = {}
    for params, files in packets:
        if "opposite-exchange.json" not in files:
            continue
        data = files["opposite-exchange.json"]
        model, energy = data["model"], data["energy"]
        key = f"{model}@{energy:g}"
        rows = report["measurements"][key]
        if (
            model != params["atom"]
            or energy != float(params["energy"])
            or key in result
            or data["row_order"]
            != [[r["angle"], r["channel"], r["panel"]] for r in rows]
        ):
            raise ValueError("Wrong atom, energy or experimental row")
        groups = selections(rows, energy)
        lo, hi = intervals(rows)
        targets = {name: np.flatnonzero(mask).tolist() for name, mask in groups.items()}
        panel = dict(rows=rows, selections=targets, donors={})
        for donor in DONORS:
            family = donor + "/J0-1"
            active = report["variants"][family + "/1"]["williams_example"]
            w = active["probability"]
            c0, c1 = [np.array(end[family]) for end in data["endpoints"]]
            v = backward_exchange.basis(np.deg2rad(active["degrees"]))
            v[[2, 4]] = 0.0  # Equal positive and negative pulse signs.
            pair = np.column_stack(
                (c0 @ backward_exchange.basis(0.0), ((1 - w) * c0 + w * c1) @ v)
            )
            replay = max(
                float(np.max(abs(encounter_spectrum.detector(pair, p) - ys)))
                for p, ys in (
                    (0, [r["original"] for r in rows]),
                    (1, active["panels"][key]["predictions"]),
                )
            )
            if replay > 1e-9:
                raise ArithmeticError(
                    f"Signed endpoint replay failed on {key}: {replay:g}"
                )

            def bound(ids, low, high):
                b = encounter_spectrum.window(pair[ids], low[ids], high[ids])
                for name in ("lower_row", "upper_row", "constant_miss"):
                    if b[name] is not None:
                        pos, side = b[name]
                        b[name] = [ids[pos], side]
                return b

            windows = {name: bound(ids, lo, hi) for name, ids in targets.items()}
            if energy == 50:
                for width in ("tight", "wide"):
                    low, high = (
                        np.array([r["data"][f"{width}_{side}"] for r in rows])
                        for side in ("low", "high")
                    )
                    windows[width] = bound(targets["all"], low, high)
            panel["donors"][donor] = dict(
                pair=pair.tolist(),
                windows=windows,
                maximum_replay_error=replay,
                degrees=active["degrees"],
                mark_probability=w,
            )
        result[key] = panel
    if set(result) != PANELS:
        raise ValueError("Missing or unexpected hydrogen panels")
    return dict(inputs=hashes, panels=result)


if __name__ == "__main__":
    packets, hashes = parents(
        ("hydrogen-backward-direction", "hydrogen-backward-direction-comparison"),
        revision_group=lambda p: "atom" in p,
    )
    evidence("encounter-fractions", make(packets, hashes))
    verdict("diagnostic")
