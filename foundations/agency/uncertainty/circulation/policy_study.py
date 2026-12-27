"""Use a retained training count to choose a held-out response under unknown loss."""
from . import game_study as parent, policy as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-trustgate"
FILES = [*parent.FILES,parent.__file__,D/"policy.py",D/"test_policy.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"n{i}" for i in (*range(65),80,96,112,128,160,192,224,256)],
         *[f"d{i}" for i in (1,2,5,10,20,30,40,50)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_policy")
    i = int(part[1:])
    return lab.check(i) if part[0]=="n" else lab.check(16,i)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    pilot = rows["n16"]
    if not pilot["trained"]>pilot["fixed"]>pilot["reversed"]:
        flags.append("calibration")
    return dict(flags=flags,tests=rows["tests"]["tests"],pilot=pilot,
                scores=[[i,rows[f"n{i}"]["threshold"],rows[f"n{i}"]["trained"]]
                        for i in (0,1,2,4,8,16,32,64,128,256)])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
