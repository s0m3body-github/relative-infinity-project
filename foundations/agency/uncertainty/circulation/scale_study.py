"""Normalize cell volumes and certify longer horizons with strict integer margins."""
from . import prior_study as parent, scale as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-volumes"
FILES = [*parent.FILES,parent.__file__,D/"scale.py",D/"test_scale.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"p{i}" for i in range(24)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_scale")
    j,i = divmod(int(part[1:]),8)
    return lab.search(i+25,j)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    hits = {}
    missed = []
    for n in range(25,33):
        kept = []
        for k,r in rows.items():
            if r.get("n")!=n:
                continue
            if r["ok"]:
                assert lab.verify(n,list(map(int,r["weight"])))["ok"]
                kept.append(k)
            else:
                missed.append([k,r["status"],r.get("wrong")])
        if not kept:
            flags.append(n)
        hits[str(n)] = kept
    return dict(flags=flags,tests=rows["tests"]["tests"],bounds=hits,misses=missed)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
