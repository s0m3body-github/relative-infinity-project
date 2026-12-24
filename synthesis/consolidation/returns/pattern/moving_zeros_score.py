"""Agreement of two winding grids is diagnostic and does not guarantee completeness."""
from itertools import product
from rip_queue.science import evidence, verdict
from ...shear.summarize import collect
from . import moving_zeros as z


def evaluate():
    source = z.archive()
    rows,hashes = collect("recurring-moving-zeros-run",z.GRID,lambda r:r["inputs"]==source)
    groups,flags = {},[]
    for sep,j in product(z.GRID["separation"],z.GRID["phase"]):
        name = sep+"/"+j
        a,b = [rows[sep,j,n] for n in z.GRID["scan"]]
        def distance(r,s):
            return abs(r["angle"]-s["angle"])+abs(r["rapidity"]-s["rapidity"])
        roots = b["roots"]
        errors = [min((distance(r,s) for s in a["roots"]),default=10.) for r in roots]
        symmetry = [min(abs(r["angle"]-s["angle"])+abs(r["rapidity"]+s["rapidity"])
                  for s in roots) for r in roots]
        if (len(a["roots"])!=len(roots) or a["issues"] or b["issues"] or
            max(errors+symmetry+[0.])>1.e-5 or b["winding"]!=len(roots)):
            flags.append(name)
        groups[name] = dict(roots=roots,step=errors,symmetry=symmetry,coarse=a,refined=b)
    return dict(inputs=hashes,archive=source,groups=groups,flags=flags)


if __name__=="__main__":
    evidence("summary",evaluate())
    verdict("diagnostic")
