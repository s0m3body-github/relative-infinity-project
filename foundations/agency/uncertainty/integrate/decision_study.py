"""Resolve when retained readings first change the optimal physical action."""
from . import meter_study as parent, decision as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from fractions import Fraction as F
D = parent.D
NAME = "agency-likelihood"
FILES = [*parent.FILES,parent.__file__,D/"decision.py",D/"test_decision.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
GRID = [F(x,10**7) for x in (0,10000,50000,84173,84174,100000,200000,500000,1000000,10000000)]
PARTS = ["tests",*(f"n{i}" for i in range(len(GRID))),*(f"c{i}" for i in range(4*len(GRID)))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_decision")
    k = int(part[1:])
    if part[0]=="n":
        return lab.evidence(GRID[k])
    return lab.belief(GRID[k//4],(F(0),F(1,10),F(1,2),F(1))[k%4])


def review(rows):
    a,c = (F(99,100)**i for i in (8,90))
    ratios = [(1+a)**3*(1-a),(1+a+2*c)**3*(1-a)]
    flags = [k for k,y in rows.items() if y["flags"]]
    if not ratios[0]<1<ratios[1] or rows["n5"]["first"]!=4:
        flags.append("fourth")
    return dict(flags=flags,first=[rows["n"+str(i)]["first"] for i in range(len(GRID))],
                tests=rows["tests"]["tests"],ratio=[float(x) for x in ratios],
                percent=rows["n5"]["history"][:6],common=[rows["c"+str(i)] for i in (20,21,22,23,39)])

if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
