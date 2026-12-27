"""How much of a returning phase can eighty two separated extra sites recover."""
from . import flight_study as parent, local as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-sitelimit"
FILES = [*parent.FILES,parent.__file__,D/"local.py",D/"test_local.py",D/"flight.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"r{i}" for i in (*range(1,65),80,96,112,128)],*[f"w{i}" for i in range(1,11)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_local")
    n = int(part[1:])
    method = lab.transpose if part[0]=="w" else lab.measure
    results = [method(n,reverse) for reverse in (False,True)]
    return dict(flags=[a for r in results for a in r["flags"]],pair=results)


def review(rows):
    return dict(flags=[k for k,v in rows.items() if v["flags"]],tests=rows["tests"]["tests"],
                checked=sum(k.startswith("r") for k in rows),
                first=[rows[f"r{i}"]["pair"][0] for i in range(1,9)],
                spectrum=rows["w10"])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
