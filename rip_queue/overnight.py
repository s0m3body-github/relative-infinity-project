"""Cross-check matched collision refinements and the independent laboratory readouts."""

from itertools import product
import sys

from .parallel_reductions import parents
from .science import evidence, verdict

PLACEMENTS = {
    ("at-splitter", 0, 0),
    ("at-splitter", 0, 500),
    ("pre-brake", 1000, 0),
    ("pre-brake", 1000, 500),
    ("pre-brake", 1500, 250),
    ("pre-brake", 2000, 0),
    ("pre-brake", 2000, 500),
    ("pre-brake", 2000, 1000),
    ("pre-brake", 2000, 3000),
    ("pre-brake", 2500, 1000),
    ("pre-brake", 3000, 0),
    ("pre-brake", 3000, 500),
    ("pre-brake", 3000, 2000),
    ("pre-brake", 4000, 500),
    ("drift", 1000, 500),
    ("drift", 2000, 500),
}


def laboratory():
    packets, hashes = parents(
        (
            "stanford-bragg-placement",
            "florence-middle-pulse",
            "cesium-optical-step",
            "stanford-bragg-pulse",
        ),
        revision_group=lambda p: (
            "initial" if "kick_us" in p and "pair_us" not in p else "controls"
        ),
    )
    settings, gates, optics, trains = {}, {}, [], []
    for p, files in packets:
        if "shared-position.json" in files:
            r = files["shared-position.json"]
            key = p["clock"], p["pair_us"], p["kick_us"]
            settings.setdefault(key, {})[p["resolution"]] = {
                k: r[k]
                for k in ("minimum_largest_absolute_stat_pull", "weights", "baseline_m")
            }
        elif "middle-pulse.json" in files:
            r = files["middle-pulse.json"]
            gates.setdefault(p["half_gap_us"], {})[p["resolution"]] = {
                k: v for k, v in r.items() if k != "reads"
            }
        elif "cesium-step.json" in files:
            optics.append(files["cesium-step.json"]["summary"])
        else:
            r = files["bragg-pulse.json"]
            trains.append(
                dict(
                    parameters=p,
                    crossings=r["crossings"],
                    best_sample=r["minimax_sample"]["reference_pass"],
                    reference_count=r["reference_count"],
                )
            )
    if (
        set(settings) != PLACEMENTS
        or set(gates) != {"0", "12", "1000"}
        or len(optics) != 1
        or len(trains) != 28
        or any(
            set(v) != {"coarse", "fine"} for v in [*settings.values(), *gates.values()]
        )
    ):
        raise ValueError("Incomplete laboratory preparations or controls")
    return dict(
        inputs=hashes,
        trains=trains,
        fluorescence_phase_step=optics[0],
        florence=gates,
        minimum_over_tested_fine_lower_bounds=min(
            v["fine"]["minimum_largest_absolute_stat_pull"] for v in settings.values()
        ),
        placements=[
            dict(clock=c, pair_us=p, kick_us=k, **v)
            for (c, p, k), v in sorted(settings.items())
        ],
    )


def collision():
    packets, hashes = parents("hex-tail-score")
    grids = {"base": 32, "radial": 32, "angular": 24, "joint": 24}
    keys = ("summed", "ratio", "two_s_20")
    data = {}
    for p, files in packets:
        r = files["joint-score.json"]
        target, grid = p["target"], p["grid"]
        if (
            int(p["through"]) != grids[grid]
            or r["through"] != int(p["through"])
            or str(r["target"]) != target
            or r["grid"] != grid
        ):
            raise ValueError("Incorrect collision grid, cutoff or target")
        rows = {}
        for label, val in r["results"].items():
            panel = val["panel"]
            total = next(
                q for q in panel if (q["angle"], q["component"]) == (100, "summed")
            )
            forward = next(
                q for q in panel if (q["angle"], q["component"]) == (20, "2s method 2")
            )
            ys = (
                total["observed"],
                val["ratio"] - val["ratio_residual"],
                forward["observed"],
            )
            ws = (total["width"], val["printed_ratio_width"], forward["width"])
            signed = [(val[k] - y) / w for k, y, w in zip(keys, ys, ws, strict=True)]
            rows[label] = dict(
                values=[val[k] for k in keys],
                signed_printed_widths=signed,
                all_three=all(abs(t) <= 1.0 for t in signed),
                flux_defect=val.get("flux_defect"),
            )
        data[target, grid] = rows
    if set(data) != set(product(("34", "36"), grids)):
        raise ValueError("Missing matched target or grid")
    differences = {}
    for n in ("34", "36"):
        diff = {}
        for name in ("incident", "calibrated_exit", "born", "truncated"):

            def values(grid, cut):
                label = {
                    "born": f"ECS_through_{cut}_with_Born_tail",
                    "truncated": f"ECS_through_{cut}",
                }.get(name, f"J0-{cut}_{name}")
                return data[n, grid][label]["values"]

            at = {g: values(g, 24) for g in grids}
            diff[name] = dict(
                at_24=at,
                radial_minus_base=[u - v for u, v in zip(at["radial"], at["base"])],
                angular_minus_base=[u - v for u, v in zip(at["angular"], at["base"])],
                joint_minus_radial_minus_angular_plus_base=[
                    j - r - a + b
                    for j, r, a, b in zip(
                        at["joint"], at["radial"], at["angular"], at["base"]
                    )
                ],
                change_24_to_32={
                    g: [u - v for u, v in zip(values(g, 32), at[g])]
                    for g in ("radial", "base")
                },
            )
        differences[n] = diff
    return dict(
        inputs=hashes,
        observables=keys,
        comparisons=differences,
        detectors=[
            dict(target=k[0], grid=k[1], results=v) for k, v in sorted(data.items())
        ],
    )


def collision_energy():
    packets, hashes = parents("hydrogen-phase-energy")
    result = {}
    counts = {"16.5": 37, "50": 28, "54": 14, "54.4": 69, "100": 25}
    anchor = None
    for p, files in packets:
        r = files["spin-energy.json"]
        n, e = p["target"], p["energy"]
        if (
            str(r["target"]) != n
            or r["energy_eV"] != float(e)
            or len(r["rows"]) != counts[e]
            or (anchor is not None and r["parameters"] != anchor)
        ):
            raise ValueError(
                "Inconsistent frozen phases, target, energy or measured panel"
            )
        anchor = r["parameters"]
        result[n, e] = dict(
            target=n,
            energy_eV=float(e),
            summary=r["summary"],
            calibration_strength=r["original_100eV_strength"],
            max_identity_difference=r["max_identity_difference"],
        )
    if set(result) != set(product(("34", "36"), counts)):
        raise ValueError("Missing target or energy")
    return dict(inputs=hashes, parameters=anchor, panels=list(result.values()))


if __name__ == "__main__":
    name = sys.argv[1]
    result = {
        "laboratory": laboratory,
        "collision": collision,
        "spin-energy": collision_energy,
    }[name]()
    evidence(name, result)
    verdict("diagnostic")
