"""Preserve each simulated control and identify missing or conflicting refinements."""
from itertools import product
from pathlib import Path
from rip_queue.data import sha
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence,verdict
from . import geometry as g


def collect(recipe,grid,verify):
    packets,hashes = parents(recipe)
    rows = {}
    for par,files in packets:
        r = files["reading.json"]
        key = tuple(par[k] for k in grid)
        if key in rows or par!=r["parameters"] or not verify(r):
            raise ValueError(f"inconsistent parent {key}")
        rows[key] = r
    if set(rows)!=set(product(*grid.values())):
        raise ValueError("incomplete parameter grid")
    return rows,hashes


def evaluate():
    source = sha(Path(g.__file__))
    rows,hashes = collect("shear-tilt",g.GRID,lambda r:r["source"]==source and r["count"]==g.COUNT)
    groups,flags = {},[]
    for profile,slope,order in product(*list(g.GRID.values())[:3]):
        key = "/".join((profile,slope,order))
        grid = [rows[profile,slope,order,h] for h in g.GRID["pitch"]]
        last = grid[-1]
        one = profile in ("line","diagonal")
        trend = [[r["errors"]["same"][i] for i in ("energy","momentum")] for r in grid]
        if (any((r["fit"] is None)!=one or r["reverse"]>1.e-9 or r["speed"]>=1 for r in grid)
            or (not one and max(abs(x-1) for x in last["fit"])>.003)
            or max(trend[-1])>.005 or last["errors"]["no_trace"]["momentum"]<.9
            or (not one and last["errors"]["soft"]["energy"]<.01)):
            flags.append(key)
        groups[key] = dict(trend=trend,fit=last["fit"],singular=last["singular"],
                           errors=last["errors"],max_speed=last["speed"])
    rich = [x for x in groups.values() if x["fit"] is not None]
    return dict(inputs=hashes,source=source,flags=flags,groups=groups,
                max_reversal=max(r["reverse"] for r in rows.values()),
                max_same=max(max(x["trend"][-1]) for x in groups.values()),
                greatest_coefficient_error=max(abs(y-1) for x in rich for y in x["fit"]),
                min_soft_error=min(x["errors"]["soft"]["energy"] for x in rich),
                min_no_trace_error=min(x["errors"]["no_trace"]["momentum"] for x in groups.values()))


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
