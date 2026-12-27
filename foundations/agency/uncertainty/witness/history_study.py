"""All spatial subsets under a common active repair protocol."""
from . import history as h, local_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-transcript"
FILES = [*parent.FILES,parent.__file__,D/"history.py",D/"test_history.py",
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"{axis}{mask}" for axis in "XYZP" for mask in range(16))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_history")
    start,end,laps = h.targets(part[0])
    access = int(part[1:])
    flags = []
    shots = {}
    for key,p,q in (("initial",start,h.ZERO),("final",h.ZERO,end),("change",start,end)):
        for mode in ("all","address"):
            trial = h.path(p,q,access,laps,read=mode)
            if bool(trial)!=h.contract(p,q,access,laps,read=mode):
                flags.append([key,mode])
            if mode=="address":
                if key!="change" and trial:
                    flags.append(["unexpected",key])
                shots[key+"_address"] = trial and trial["count"]
            else:
                shots[key] = trial
    shots["first"] = h.path(start,h.ZERO,access,laps,early=True)
    if shots["initial"] and shots["final"]:
        shots["disagree"] = h.meet(shots["initial"],shots["final"])
        if len(shots["disagree"])%2:
            flags.append("incompatible")
    if access==15 and not all(shots[k] for k in ("initial","final","change")):
        flags.append("missing")
    return dict(flags=flags,**shots)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for a in "XYZP":
        series = [rows[a+str(i)] for i in range(16)]
        items = {}
        for k in ("initial","final","change"):
            costs = [r[k] and r[k]["count"] for r in series]
            for i,c in enumerate(costs):
                if c is not None and any((costs[j] or 999)>c for j in range(16) if i&j==i):
                    flags.append([a,i,k])
            items[k] = costs
        items["earliest"] = [r["first"] and r["first"]["last"] for r in series]
        items["shared"] = {k:series[15][k] for k in ("initial","final","disagree","change_address")}
        report[a] = items
    return dict(flags=flags,tests=rows["tests"]["tests"],series=report)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
