"""Check both input orderings of the coherent accumulator against the saved optimum."""
from . import scope_study as parent, compress as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-fold"
FILES = [*parent.FILES,parent.__file__,D/"scope.json",D/"compress.py",D/"test_compress.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}-{j}-{b}" for tag in ("uniform","pair")
                   for j in range(len(parent.ANGLES)) for b in (0,1))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_compress")
    tag,k,b = part.split("-")
    return c.evolve(tag,int(k),bool(int(b)))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    series = {}
    deviation = 0.
    for tag in ("uniform","pair"):
        series[tag] = []
        for j,t in enumerate(parent.ANGLES):
            x,y = (rows[f"{tag}-{j}-{b}"] for b in (0,1))
            deviation = max(deviation,*(abs(a-b) for key in ("initial","final")
                                         for a,b in zip(x[key],y[key])))
            series[tag].append([t,x["initial"][0],x["final"][0],x["old_gap"]])
    if deviation>1e-10:
        flags.append("basis")
    return dict(flags=flags,tests=rows["tests"]["tests"],series=series,
                span=c.span(),ordering=deviation,
                worst=max(y.get("residual",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
