"""Schedule and score the shared-latency experiment with two reserved clocks."""

from itertools import product
from collections import Counter, defaultdict
import sys
import numpy as np
from rip_queue.science import evidence, verdict
from . import baselines as b

LEVELS = {"baselines": (256, 512), "distance": (768,)}
CLEAN = "constant/0.0"


def grid(n, material):
    return dict(
        n=[n],
        material=[material],
        radius=["0.5625", "0.8125"],
        power=[4, 5],
        frequency=[5, 9],
        speed=["0.8", "0.9", "0.95", "1"],
    )


def cells(n, material):
    g = grid(n, material)
    return [dict(zip(g, x)) for x in product(*g.values())]


def summary(rows, v):
    counts = Counter()
    for r in rows:
        costs = r["costs"]
        if (
            len(costs) != len(b.SPEEDS)
            or b.SPEEDS[costs.index(min(costs))] != r["speed"]
        ):
            raise ValueError("Inconsistent inference")
        counts["tie" if costs.count(min(costs)) > 1 else str(r["speed"])] += 1
    h = np.array([r["held"] for r in rows])
    s = np.array([r["signed"] for r in rows])
    d = np.array([r["delay"] - r["true_delay"] for r in rows])
    o = np.array([r["offsets"] for r in rows]) - np.array(
        [r["true_offsets"] for r in rows]
    )
    if not all(np.isfinite(a).all() for a in (h, s, d, o, [r["costs"] for r in rows])):
        raise ValueError("Nonfinite receiver result")
    return dict(
        draws=len(rows),
        correct=counts[str(v)],
        ties=counts["tie"],
        selected=dict(counts),
        fixed=sum(r["fixed"] == v for r in rows),
        first=sum(r["first"] == v for r in rows),
        delay_error=np.percentile(d, [5, 50, 95]).tolist(),
        worst_offset=float(abs(o).max()),
        median=np.median(h, axis=0).tolist(),
        worst=h.max(axis=0).tolist(),
        signed_range=[s.min(axis=0).tolist(), s.max(axis=0).tolist()],
        both_below=int((h.max(axis=1) < 0.01).sum()),
    )


def panel(n, material, packets):
    expected = cells(n, material)
    if (
        len(packets) != len(expected)
        or any(p not in expected for p, _ in packets)
        or any(sum(q == p for q, _ in packets) != 1 for p in expected)
    ):
        raise ValueError("Incomplete physical grid")
    groups = defaultdict(list)
    cases = []
    conditions = {f"{c}/{sigma}" for c in b.CONDITIONS for sigma in b.NOISE}
    for p, files in packets:
        w = files["network.json"]
        if (
            w["steps"] != n * 2
            or len(w["relative_network"]) != 10
            or set(w["scores"]) != conditions
        ):
            raise ValueError("Incomplete field or receiver records")
        integrity = (
            w["energy_error"] < 1e-8
            and w["gauss"] < 1e-8
            and abs(w["mass_dipole"] - float(material == "free")) < 1e-10
            and all(
                abs(w[k]) < 1e-10
                for k in ("support_charge", "support_dipole", "static_charge")
            )
        )
        e = max(*w["relative_network"], *w["relative"].values())
        cases.append(dict(parameters=p, integrity=integrity, error=e))
        for c, rows in w["scores"].items():
            if len(rows) != b.DRAWS:
                raise ValueError("Missing draws")
            groups[p["speed"], c].extend(rows)
    results = {
        v: {c: summary(groups[v, c], float(v)) for c in sorted(conditions)}
        for v in grid(n, material)["speed"]
    }
    return dict(
        n=n,
        material=material,
        integrity=all(x["integrity"] for x in cases),
        below=sum(x["error"] < 0.01 for x in cases),
        cases=cases,
        worst=max(cases, key=lambda x: x["error"]),
        results=results,
    )


def combine(study, packets):
    keys = {(n, m) for n in LEVELS[study] for m in b.MATERIAL}
    if (
        len(packets) != len(keys)
        or {(p["n"], p["material"]) for p, f in packets} != keys
    ):
        raise ValueError("Incomplete material panels")
    panels = []
    summed = {}
    for p, files in packets:
        a = files["panel.json"]
        if any(a[k] != p[k] for k in ("n", "material")):
            raise ValueError("Mismatched panel")
        panels.append(a)
    for n in LEVELS[study]:
        here = [x for x in panels if x["n"] == n]
        groups = defaultdict(list)
        for a in here:
            for scores in a["results"].values():
                for c, z in scores.items():
                    groups[c].append(z)
        metrics = {
            c: dict(
                {
                    k: sum(z[k] for z in g)
                    for k in (
                        "draws",
                        "correct",
                        "ties",
                        "both_below",
                        "first",
                        "fixed",
                    )
                },
                worst=np.max([z["worst"] for z in g], axis=0).tolist(),
            )
            for c, g in sorted(groups.items())
        }
        summed[str(n)] = dict(
            below=sum(x["below"] for x in here),
            worst=max((x["worst"] for x in here), key=lambda x: x["error"]),
            scores=metrics,
        )
    fine = summed[str(max(LEVELS[study]))]
    clean = fine["scores"][CLEAN]
    ok = (
        all(a["integrity"] for a in panels)
        and fine["worst"]["error"] < 0.01
        and clean["correct"]
        == clean["both_below"]
        == clean["draws"]
        == 32 * len(b.MATERIAL) * b.DRAWS
    )
    return dict(study=study, passed=ok, levels=summed, panels=panels)


def main(action, *args):
    if action == "solve":
        n, m, a, p, f, v = args
        evidence("network", b.simulate(int(n), m, float(a), int(p), int(f), float(v)))
        verdict("diagnostic")
        return
    from rip_queue.parallel_reductions import parents

    if action == "panel":
        n, m = args
        packets, hashes = parents("pulse-baseline-" + n)
        result = panel(int(n), m, packets)
        evidence("panel", dict(result, inputs=hashes))
        verdict("diagnostic" if result["integrity"] else "gap")
    elif action == "score":
        packets, hashes = parents("pulse-baseline-panel")
        result = combine(args[0], packets)
        evidence("score", dict(result, inputs=hashes))
        verdict("pass" if result["passed"] else "gap")
    else:
        raise ValueError(action)


if __name__ == "__main__":
    main(*sys.argv[1:])
