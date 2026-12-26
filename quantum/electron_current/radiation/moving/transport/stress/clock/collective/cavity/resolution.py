"""Keep the driving histories fixed while increasing the relative-wave quadrature."""
import json
import numpy as np
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from .fringe_study import HERE, FILES as EARLIER
from . import fringe as f

FILES = [*EARLIER, *(HERE/p for p in ("fringe_study.py", "fringes.json", "resolution.md",
                                      "resolution-push.json", "test_resolution.py"))]
ORDERS = (576, 768, 1152, 1536)
PARTS = ["tests", "control"]+[f"{kind}-{i}-{n}" for kind in ("local", "internal")
                              for i in range(3) for n in ORDERS]


def selected(row, sample):
    v = row["cases"]["local-shared-1-prepared-32"][0]["results"][sample]["values"]
    return [v[name][-1] for name in ("ordinary", "matched")]


def evaluate(part):
    if part in ("control", "tests"):
        return tests(__package__+(".test_resolution" if part == "tests" else ".test_fringe"))
    kind, index, order = part.split("-")
    i, n = int(index), int(order)
    # This worker registers a new quadrature key only for its own lifetime.
    grid = "wide-"+order
    if n not in ORDERS or grid in f.internal.GRIDS:
        raise ValueError(grid)
    f.internal.GRIDS[grid] = (n, .32)
    try:
        pair = f.system(kind, i, grid)
        axes = f.gates(pair, kind, i, grid)
    finally:
        del f.internal.GRIDS[grid]
    histories = json.loads((HERE/"motion.json").read_bytes())["results"]
    controls = f.controls(pair, axes)
    cases, flags = {}, []
    for key, source in histories.items():
        if source.get("kind") != kind or source["n"] != 32 or source["mode"] not in ("prepared", "kick"):
            continue
        m = f.c.material(kind, source["variant"], source["held"])
        cases[key] = [f.receiver(pair, axes, m, source, j, i, grid) for j in (0, 1)]
    matched = max(max(row["matched"] for row in group) for group in cases.values())
    if (len(cases) != 8 or matched >= 1e-5 or
            max(f.deviation(z, "matched") for z in controls.values()) >= 1e-5):
        flags.append("replay")
    return dict(order=n, receiver=i, kind=kind, gap=pair[1]["e"][0]-pair[0]["e"][0],
                cases=cases, matched=matched, controls=controls, flags=flags)


def readings(row):
    return {f"{key}-{t['radius']}-{sample}-{gate}-{j}": v
            for key, group in row["cases"].items() for t in group
            for sample, rec in t["results"].items() for gate, values in rec["values"].items()
            for j, v in enumerate(values)}


def review(rows):
    flags, comparison, sign = [], {}, {}
    for kind in ("local", "internal"):
        for i in range(3):
            prefix = f"{kind}-{i}"
            cases = [readings(rows[f"{prefix}-{order}"]) for order in ORDERS]
            changes = []
            for old, new in zip(cases, cases[1:]):
                worst = max(old, key=lambda k: abs(old[k]-new[k]))
                changes.append(dict(name=worst, value=new[worst], change=abs(old[worst]-new[worst])))
            comparison[prefix] = changes
    for sample in ("8", "exact"):
        data = [selected(rows[f"local-2-{order}"], sample) for order in ORDERS]
        sign[sample] = data
        if data[-1][0] <= .01 or data[-1][1] >= -.01 or max(abs(np.subtract(data[-1], data[-2]))) >= .001:
            flags.append("sign-"+sample)
    return dict(comparison=comparison, selected=sign, matched=max(rows[k]["matched"] for k in PARTS[2:]),
                flags=flags)


if __name__ == "__main__":
    run("scale-resolution", PARTS, FILES, evaluate, review)
