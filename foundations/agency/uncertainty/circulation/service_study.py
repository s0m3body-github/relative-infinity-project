"""Compare Bayesian choices with physically propagated earlier target contacts and independent tapes."""
from . import target_study as parent, service as lab
from synthesis.consolidation.world.relational.reflector.batch import run, tests
import json
D = parent.D
NAME = "agency-teacher"
FILES = [*parent.FILES,parent.__file__,D/"service.py",D/"test_service.py",D/"service-plan.md",D/"service-plan-push.json",D/"target.json",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*[f"n{i}" for i in (*range(1,49),64,96,128,192,256)],
         *[f"t{i}" for i in range(30)],*[f"c{i}" for i in range(12)]]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_service")
    i = int(part[1:])
    if part[0]=="n":
        return lab.verify(i)
    if part[0]=="t":
        period = (64,128,256)[i//10]
        d = 1+i%10
        quiet = lab.stream(d,period,False)
        active = lab.stream(d,period,True)
        lag = period*3+30-208
        ok = abs(quiet-lab.P[d-1])<1e-10 and active<=quiet+1e-11
        return dict(flags=[] if ok else ["duration"],period=period,depth=d,
                    quiet=quiet,active=active,dispatch_slack=lag)
    step = (.15,.04,.01)[i//4]
    flag = i%2
    limit = (2,10)[(i//2)%2]
    answer = lab.touch(flag,limit,step)
    ok = answer["error"]<1e-8 and answer["seen"]==flag*int(limit==10)
    return dict(flags=[] if ok else ["route"],speed=1,control=flag,step=step,limit=limit,**answer)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    cells = sorted((y for y in rows.values() if "games" in y),key=lambda x:x["games"])
    first = next((x for x in cells if x["witness"]),None)
    cost = json.loads((D/"policy.json").read_bytes())["audit"]["pilot"]
    # Find the first total budget 3G at which training on 32 flights
    # then playing G-11 times beats G blind plays in expected total wins.
    at = next(i for i in range(12,50000) if (i-11)*cost["trained"]>i*cost["fixed"])
    return dict(flags=flags,tests=rows["tests"]["tests"],first=first,amortized=at,
                contact=rows["c11"],worst=max(x["error"] for x in cells),
                selected=[[x[k] for k in ("games","score","greedy","visits","tape","redraw","early")]
                          for x in cells if x["games"] in (1,2,4,8,16,32,64,128,256)])


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
