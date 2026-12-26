"""Compare unrestricted, passive and single-quadrature sources on immutable targets."""
from pathlib import Path
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import certificate as c, counting, resources

HERE = Path(__file__).parent
PARTS = (["tests","rates","caps"] + ["gram-"+tag for tag in c.FILES]
         + [f"count-{t}-{s}-{a}" for t in ("40","40b") for s in (1,2) for a in (0,2)]
         + [f"profile-{k}" for k in range(10)])
FILES = [*(HERE/f for f in ("certificate.py","counting.py","resources.py","test_count.py",
                            "test_source.py","test_resources.py","protocol.md","count-protocol.md")),
         *sorted((HERE/"input").glob("hp*")),
         "rip_queue/recipes/phase-source-run.json","rip_queue/recipes/phase-source-score.json",
         "rip_queue/studies/phase-source.json"]


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("source","count","resources")])
    if part=="caps":
        return dict(caps={str(n):c.cap(n) for n in (1,100,10000,1000000)},flags=[])
    if part=="rates":
        return resources.actions()
    kind,tag,*more = part.split("-")
    if kind=="gram":
        return c.report(tag)
    if kind=="count":
        return counting.minimum(tag,int(more[0]),-int(more[1]))
    L = 2**int(tag)
    data = [resources.sine(mult*L,L) for mult in (6,12,24,48)]
    return dict(rows=data,flags=[r for r in data if r["flags"]])


def review(groups):
    minima,flags = {},[]
    for key in PARTS:
        if not key.startswith("count-"):
            continue
        row = groups[key]
        y = c.load(row["tag"])
        n, s, a = row["n"],row["sides"],row["angle"]
        hi = counting.primal(y,s,a,n,row["kernel"])
        lo = counting.separate(y,s,a,n-1,row["dual"])
        minima[key] = [n,hi,lo]
        if n<groups["gram-"+row["tag"]]["tables"][str(s)]["lower"]:
            flags.append(key)
    return dict(flags=flags,counts=minima,tests=groups["tests"]["tests"])


if __name__ == "__main__":
    run("phase-source",PARTS,FILES,evaluate,review)
