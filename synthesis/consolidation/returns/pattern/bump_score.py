"""Read the peaks as well as the fixed receiver. The supplied values are approximate."""
from rip_queue.science import evidence,verdict
from ...shear.summarize import collect
from . import bump as b

# (central percent, absolute position of strongest maximum) at 0 and pi, supplied 22 Dec.
EXTERNAL = {"0":[(60.88,0.),(1.05,21.1)],"1":[(60.03,0.),(.35,25.1)],
            "linear":[(26.78,0.),(.98,48.4)]}


def evaluate():
    source = b.o.archive()
    rows,hashes = collect("recurring-bump-run",b.GRID,lambda r:r["inputs"]==source
                          and len(r["frames"])==1 and r["frames"][0]["t"]==200)
    cases,flags = {},[]
    for law,reference in EXTERNAL.items():
        for phase,(fraction,peak) in zip(("0","16"),reference,strict=True):
            tag = law+"/"+phase
            grid = [rows["12",phase,law,n] for n in b.GRID["resolution"]]
            r = grid[-1]
            first,last = [row["frames"][0] for row in grid]
            def values(v):
                return 100*v["fraction"],abs(v["strongest"][0][0])
            p,x = values(last)
            q,y = values(first)
            errors = {k:last["integrals"][k]-v for k,v in r["initial"].items()}
            if abs(errors["Q"])>1.e-8 or abs(errors["P"])>.0005 or abs(errors["E"])>.0005 or last["symmetry"]>1.e-7:
                flags.append(tag)
            cases[tag] = dict(percent=p,peak=x,reported=[fraction,peak],delta=[p-fraction,x-peak],
                             step=[p-q,x-y],changes=errors,grid=grid)
    return dict(inputs=hashes,archive=source,cases=cases,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
