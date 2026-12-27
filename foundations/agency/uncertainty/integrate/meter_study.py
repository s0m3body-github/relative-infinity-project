"""Test independent laboratory meters and all separations of the eight critical spins."""
from . import replay_study as parent, meter as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-labs"
FILES = [*parent.FILES,parent.__file__,D/"meter.py",D/"test_meter.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{tag}{i}" for tag,n in (("s",4),("p",3),("b",16)) for i in range(n))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_meter")
    j = int(part[1:])
    if part[0]=="s":
        return lab.station(j)
    if part[0]=="p":
        return lab.flight(j)
    slots = list(lab.divisions())[j::16]
    mismatches = [a for a in slots if lab.check(a)!=lab.partition(a)]
    return dict(flags=mismatches,counts=[sum(lab.partition(a)==p for a in slots)
                                         for p in (.75,.875)])


def review(rows):
    counts = [sum(x["counts"][i] for x in rows.values() if "counts" in x) for i in range(2)]
    weights = [rows["p"+str(i)]["weight"] for i in range(3)]
    flags = [k for k,r in rows.items() if r["flags"]]
    if counts!=[3761,379] or weights!=[8,90,90]:
        flags.append("classification")
    return dict(flags=flags,tests=rows["tests"]["tests"],partitions=counts,weights=weights,
                worst=max(r.get("error",0) for r in rows.values()))

if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
