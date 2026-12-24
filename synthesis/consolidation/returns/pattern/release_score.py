"""Identify the first point where supplied work, translating shape or clock disagrees."""
from itertools import product
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import release as r


def evaluate():
    archive = r.archive()
    rows,hashes = collect("recurring-release-run",r.GRID,
        lambda v:v["inputs"]==archive and v["coast"]==28 and len(v["legs"])==3)
    output,flags = {},[]
    for law,a,drive in product(r.m.D,r.m.ANGLES,r.GRID["driver"]):
        label = "/".join((law,a,drive))
        grid = [rows[law,a,drive,"back",n] for n in r.GRID["resolution"]]
        last = grid[-1]
        def summary(v):
            out = v["legs"][0]
            return dict(reunion=v["reunion"],final_offset=v["legs"][-1]["centre"],
                residual_work=v["work"],energy_balance=v["balance"],momentum_balance=v["momentum_error"],
                drift=out["speed"],clock=out["clock_difference"],shape=out["shape"],
                missing_work=v["required"]-v["bills"][0]["work"],
                wake=out["tail_energy"],negative=out["bands"]["negative"])
        stats = list(map(summary,grid))
        mesh = {k:stats[-1][k]-stats[-2][k] for k in stats[-1]}
        issues = []
        if max(z["edge"] for z in last["legs"])>1.e-9 or last["norm"]>1.e-8:
            issues.append("edge or norm")
        if last["balance"]>.001 or last["momentum_error"]>.001:
            issues.append("energy or momentum")
        if abs(mesh["reunion"])>.005 or abs(mesh["shape"])>.005 or abs(mesh["clock"])>.002:
            issues.append("resolution")
        if issues:
            flags.append([label,issues])
        output[label] = dict(stats=stats,mesh=mesh,finest=last,flags=issues)
    return dict(inputs=hashes,archive=archive,groups=output,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
