"""Frozen panels, cross-resolution comparisons and evidence for the pulse follow-ups."""

from itertools import product
from pathlib import Path
import json
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from rip_queue.progress import report
from . import modes, solve, review

HERE = Path(__file__).parent
ORIGINAL = ("supported", "unsupported", "driven")
FIELDS = ("q", *solve.SENSORS, "u")
PARAMS = (
    "n",
    "mode",
    "radius",
    "power",
    "frequency",
    "speed",
    "temporal",
    "rule",
    "omega",
    "eta",
)
STUDIES = ("spatial", "support", "refinement")


def design(study):
    def grid(n, mode, rule, steps, omega=0, eta=0):
        return dict(
            n=[n],
            mode=[mode],
            radius=["0.5", "0.75"],
            power=[6, 3],
            frequency=[7, 3] if study != "support" else [8, 4],
            speed=["0.8", "1"],
            temporal=steps,
            rule=[rule],
            omega=[omega],
            eta=[eta],
        )

    groups = {}
    if study == "refinement":
        for n in (64, 512):
            g = grid(n, "supported", "nearest", [2])
            g.update(mode=list(ORIGINAL), radius=["0.5"], power=[6], frequency=[7])
            groups[f"replay-{n}"] = g
        for mode in ORIGINAL:
            groups[f"{mode}-768"] = grid(768, mode, "nearest", [1, 2])
    elif study == "spatial":
        for n in (256, 512):
            for rule, steps in (("balanced", [1, 2]), ("fourth", [2, 4])):
                for mode in ORIGINAL:
                    groups[f"{mode}-{rule}-{n}"] = grid(n, mode, rule, steps)
    elif study == "support":
        for n in (256, 512):
            groups[f"rigid-{n}"] = grid(n, "supported", "fourth", [2])
            for omega in (2, 5, 9):
                for label, eta in (("reverse", -1), ("field", 0), ("direct", 1)):
                    groups[f"{label}-{omega}-{n}"] = grid(
                        n, "flexible", "fourth", [2], omega, eta
                    )
    else:
        raise ValueError(study)
    return groups


def expand(grid):
    return [dict(zip(grid, values)) for values in product(*grid.values())]


def key(p):
    return tuple(p[k] for k in PARAMS)


def archived_key(p):
    return "/".join(map(str, review.index(p)))


def samples(w):
    return {k: x[:: w["steps"] // 64] for k, x in w["traces"].items()}


def freeze_archive():
    waves, _, _ = review.collect()
    table = {"digest": review.DIGEST, "peaks": {}, "signed": {}}
    for panel, g in design("refinement").items():
        for p in expand(g):
            if panel.startswith("replay"):
                table["signed"][archived_key(p)] = samples(waves[review.index(p)])
            else:
                p["n"] = 512
                table["peaks"][archived_key(p)] = waves[review.index(p)]["relative"]
    (HERE / "original.json").write_text(json.dumps(table, separators=(",", ":")) + "\n")


def distance(a, b):
    return {k: review.peak(np.subtract(x, b[k])) for k, x in a.items()}


def row(p, w, archive):
    n = p["n"]
    traces = w["traces"]
    if (
        w["steps"] != n * p["temporal"]
        or set(traces) != set(FIELDS)
        or any(
            len(x) != w["steps"] + 1 or not np.isfinite(x).all()
            for x in traces.values()
        )
        or set(w["relative"]) != set(solve.SENSORS)
    ):
        raise ValueError("Missing or altered record")
    ok = (
        w["energy_error"] < 1e-8
        and w["gauss"] < 1e-8
        and abs(w["mass_dipole"] - float(p["mode"] == "unsupported")) < 1e-10
        and all(
            abs(w[k]) < 1e-10
            for k in ("support_dipole", "support_charge", "static_charge")
        )
        and all(w["peaks"][k] > 0 for k in solve.SENSORS)
    )
    signed = samples(w)
    replay = None
    if n in (64, 512) and p["rule"] == "nearest":
        replay = max(distance(archive["signed"][archived_key(p)], signed).values())
        ok &= replay < 1e-10
    worst = max(w["relative"].values())
    old = None
    if n >= 512 and p["frequency"] in (3, 7):
        baseline = dict(p, n=512, temporal=min(2, p["temporal"]))
        old = archive["peaks"][archived_key(baseline)]
    delayed = all(w["errors"][k] < w["instant_error"][k] for k in solve.SENSORS)
    resolved = all(
        w["errors"][k] < w["wrong_speed_error"][k] for k in ("clock", "slant_clock")
    )
    t = np.arange(w["steps"] + 1) * w["dt"]
    obs = review.receiver_scores(t, traces)
    alt = "0.8" if p["speed"] == "1" else "1"
    votes = {
        k: bool(obs[k][p["speed"]] < obs[k][alt])
        for k in ("synchronized", "electric_timing", "free_timing")
    }
    extra = {}
    if p["mode"] == "flexible":
        rigid = solve.reference(
            t,
            np.asarray(traces["q"]),
            float(p["radius"]),
            p["power"],
            float(p["speed"]),
            "supported",
        )
        for k in ("clock", "slant_clock"):
            complete = np.subtract(traces[k], w["residuals"][k])
            extra[k] = review.peak(complete - rigid[k]) / w["peaks"][k]
    return dict(
        params=p,
        ok=bool(ok),
        worst=worst,
        relative=w["relative"],
        old=old,
        replay_error=replay,
        delayed=delayed,
        resolved=resolved,
        receiver=votes,
        offset=obs["offset"],
        integral=w["clock_integral"],
        energy_error=w["energy_error"],
        gauss=w["gauss"],
        early=max(w["early"][k] / w["peaks"][k] for k in solve.SENSORS),
        peaks={k: review.peak(x) for k, x in traces.items()},
        direct_support=extra,
        signed=signed,
    )


def statistics(rows):
    prior = [r for r in rows if r["old"] is not None]
    gaps = [r for r in prior if max(r["old"].values()) >= 0.01]
    worst = max(rows, key=lambda r: r["worst"])
    return dict(
        count=len(rows),
        below=sum(r["worst"] < 0.01 for r in rows),
        worst=worst["worst"],
        worst_case=worst["params"],
        old_gaps=len(gaps),
        recovered=sum(r["worst"] < 0.01 for r in gaps),
        lost=sum(max(r["old"].values()) < 0.01 and r["worst"] >= 0.01 for r in prior),
        delayed=sum(r["delayed"] for r in rows),
        resolved=sum(r["resolved"] for r in rows),
        clocks={k: sum(r["receiver"][k] for r in rows) for k in rows[0]["receiver"]},
        integrity=all(r["ok"] for r in rows),
        max_by_detector={k: max(r["relative"][k] for r in rows) for k in solve.SENSORS},
        max_early=max(r["early"] for r in rows),
        energy=max(r["energy_error"] for r in rows),
        gauss=max(r["gauss"] for r in rows),
    )


def require_grid(packets, grid):
    expected = {key(p) for p in expand(grid)}
    if len(packets) != len(expected) or {key(p) for p, _ in packets} != expected:
        raise ValueError("Missing or repeated cell")


def assess(study, panel, packets):
    require_grid(packets, design(study)[panel])
    archive = json.loads((HERE / "original.json").read_text())
    if archive["digest"] != review.DIGEST:
        raise ValueError("Wrong baseline")
    rows = [
        row(p, f["wave.json"], archive)
        for p, f in sorted(packets, key=lambda x: key(x[0]))
    ]
    return dict(rows=rows, **statistics(rows))


def combine(study, packets):
    expected = design(study)
    if len(packets) != len(expected) or {
        (p["study"], p["panel"]) for p, f in packets
    } != {(study, g) for g in expected}:
        raise ValueError("Wrong panel set")
    rows = {}
    panels = {}
    for p, f in packets:
        data = f["panel.json"]["rows"]
        require_grid([(r["params"], None) for r in data], expected[p["panel"]])
        panels[p["panel"]] = statistics(data)
        for r in data:
            rows[key(r["params"])] = r
    sequences = []
    finest = 768 if study == "refinement" else 512
    selected = []
    for _, r in sorted(rows.items()):
        p = r["params"]
        if p["n"] != finest:
            continue
        selected.append(r)
        item = {k: v for k, v in r.items() if k != "signed"}
        if study != "refinement":
            coarse = rows[key(dict(p, n=256))]
            item.update(
                coarse=coarse["relative"],
                change=distance(r["signed"], coarse["signed"]),
            )
        if p["mode"] == "flexible":
            rigid = rows[key(dict(p, mode="supported", omega=0, eta=0))]
            diff = distance(r["signed"], rigid["signed"])
            item["rigid_change"] = {
                k: diff[k] / rigid["peaks"][k] for k in FIELDS if k != "u"
            }
            item["integral_change"] = r["integral"] - rigid["integral"]
        sequences.append(item)
    summaries = {}
    for rule, step in sorted(
        {(r["params"]["rule"], r["params"]["temporal"]) for r in selected}
    ):
        summaries[f"{rule}-{step}"] = statistics(
            [
                r
                for r in selected
                if (r["params"]["rule"], r["params"]["temporal"]) == (rule, step)
            ]
        )
    valid = all(r["ok"] for r in rows.values())
    return dict(
        study=study,
        panels=panels,
        finest=finest,
        comparisons=summaries,
        sequences=sequences,
        integrity=valid,
        all_below=all(r["worst"] < 0.01 for r in selected),
        meaning="Synthetic transport at recorded motion. Prior columns use 512 nearest, temporal capped at 2. Compare each scheme separately.",
    )


def recipe(study, n):
    return f"pulse-{study}-{n}"


def main(action, *args):
    if action == "solve":
        n, mode, radius, power, frequency, speed, temporal, rule, omega, eta = args
        report(0, int(n) * int(temporal), "time steps")
        w = modes.run(
            int(n),
            float(radius),
            int(power),
            int(frequency),
            float(speed),
            mode,
            int(temporal),
            rule,
            float(omega),
            float(eta),
            progress=report,
        )
        evidence("wave", w)
        verdict("diagnostic")
        return
    from rip_queue.parallel_reductions import parents

    if action == "panel":
        study, panel = args
        n = design(study)[panel]["n"][0]
        packets, hashes = parents(recipe(study, n))
        result = assess(study, panel, packets)
        evidence("panel", dict(result, inputs=hashes))
        verdict("diagnostic" if result["integrity"] else "gap")
    elif action == "score":
        (study,) = args
        packets, hashes = parents("pulse-mode-panel")
        result = combine(study, packets)
        evidence("score", dict(result, inputs=hashes))
        verdict("pass" if result["integrity"] and result["all_below"] else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
