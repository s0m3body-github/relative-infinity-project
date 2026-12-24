"""A phase imprint is distinguishable from a travel-time delay and from a change of state."""
from itertools import product
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import probe as p


def evaluate():
    source = p.archive()
    rows,hashes = collect("recurring-probe-run",p.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for law,a,s,q in product(*list(p.GRID.values())[:4]):
        label = "/".join((law,a,s,q))
        grid = [rows[law,a,s,q,n] for n in p.GRID["resolution"]]
        last = grid[-1]
        delta = last["change"]-rows[law,a,s,"0",p.GRID["resolution"][-1]]["change"]
        tests = dict(conservation=max(abs(last[k]) for k in ("E_error","P_error"))<.0005,
                     flight=abs(last["delay"])<1.e-8,grid=abs(last["phase_error"]-grid[1]["phase_error"])<.001)
        if q=="0" or law=="0":
            tests["prediction"] = abs(last["phase_error"])<.001
        if law=="0":
            tests["reciprocal"] = abs(delta-float(q)/2)<.001
        issues = [key for key,v in tests.items() if not v]
        if issues:
            flags.append([label,issues])
        groups[label] = dict(issue=issues,grid=grid,subtracted=delta,phase=last["phase"],
                             predicted=last["prediction"],shape=last["shape"])
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
