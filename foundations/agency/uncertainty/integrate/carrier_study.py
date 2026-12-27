"""Test signed two-setting witnesses on returning carriers and price a missing outcome."""
from . import replay_study as parent, carrier as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from fractions import Fraction as F
from quantum.energy_exchange.assembly.memory.transfer.repair.bath import detector_study as old
D = parent.D
NAME = "agency-twosettings"
FILES = [*parent.FILES,parent.__file__,D/"carrier.py",D/"test_carrier.py",D/"receiver-plan.md",D/"receiver-plan-push.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
COHERENCE = [F(x) for x in (1,"1/2","1/4","1/10","1/100","1/1000",0)]
PARTS = ["tests",*(f"{tag}{i}" for tag,n in (("e",21),("p",63),("s",45)) for i in range(n))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_carrier")
    i = int(part[1:])
    if part[0]=="e":
        return lab.exact((43,18,34)[i//7],COHERENCE[i%7])
    if part[0]=="p":
        return lab.perturb(*old.CASES[i])
    return lab.all_speeds(i)


def review(rows):
    flags = [k for k,x in rows.items() if x["flags"]]
    selected = []
    for i,k in enumerate((43,18,34)):
        first = rows[f"e{7*i}"]
        other = rows[f"p{21*i}"]
        if any(abs(first[key]-other["raw"][key])>1e-10 for key in ("W","S","linear")):
            flags.append("raw")
        selected.append([k,other["rectangles"],first["S"],first["linear"],first["W"]])
    sample = [rows[f"s{i}"] for i in range(45)]
    return dict(flags=flags,tests=rows["tests"]["tests"],selected=selected,
                scan=[sum(x>1e-10 for x in seq) for seq in (
                      [r["S"]-1 for r in sample],[max(r["W"])-1 for r in sample],
                      [r["negativity"] for r in sample])],
                worst=max(y.get("error",0.) for y in rows.values()))

if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
