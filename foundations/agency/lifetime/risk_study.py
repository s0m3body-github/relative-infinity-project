"""First decisions and independent evaluation from all initial states and deadlines."""
from fractions import Fraction as F

from .batch import submit,tests
from .planner import Planner,STATES,passive
from .forward import play

PARTS = [f"h{i}" for i in range(len(STATES))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_return")
    start = STATES[int(k[1:])]
    cell = Planner(6)
    years = Planner(6,years=True)
    records,flags = [],[]
    for h in range(1,9):
        fixed = cell.pair(*start,h)
        average = years.pair(*start,h)
        buy = fixed[1]>fixed[0]
        sacrifice = buy and average[1]<average[0]
        records.append(dict(h=h,deadline=list(map(str,fixed)),mean=list(map(str,average)),
                            buy=buy,sacrifice=sacrifice,passive=str(passive(6,*start,h))))
    first = cell.decide(*start,8,(1,1))
    trials = {name:play(cell,start,8,14,**options) for name,options in (
        ("buy",dict(force=True)), ("skip",dict(force=False)), ("birth",dict(known=True)),
        ("lost",dict(forget_first=True)), ("reversed",dict(reverse=True)), ("cost",dict(bill=True)),
        *((str(n),dict(levels=n)) for n in (1,3,5,7,9,11,13,15,17)))}
    trials["renew"] = play(Planner(6,fresh=True),start,8,14,renew=True)
    trials["years"] = play(years,start,8,14)
    if [trials[a]["end"] for a in ("skip","buy")] != records[-1]["deadline"]:
        flags.append("birth mass")
    if F(trials["years"]["mean"])!=max(average):
        flags.append("years")
    if F(trials["renew"]["end"])!=passive(6,*start,8):
        flags.append("reset")
    if F(trials["birth"]["end"])!=max(cell.pair(*start,8,(1,0))):
        flags.append("known")
    matches = [n for n in (1,3,5,7,9,11,13,15,17) if F(trials[str(n)]["end"])==max(fixed)]
    if start not in ((8,7),(8,8)) and 17 not in matches:
        flags.append("uncapped")
    return dict(flags=flags,start=start,records=records,smallest=min(matches,default=None),
                rule=first[2 if buy else 1],trials=trials)


def review(rows):
    x = rows["h23"]
    flags = [k for k in PARTS if rows[k]["flags"]]
    if [r["h"] for r in x["records"] if r["buy"]] != [8]:
        flags.append("challenge")
    choices = [[*rows[k]["start"],r["h"]] for k in PARTS
               for r in rows[k]["records"] if r["buy"]]
    both = [[*rows[k]["start"],r["h"]] for k in PARTS
            for r in rows[k]["records"] if r["sacrifice"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],strict_buy=len(choices),
                opposite=both,hardest=max((rows[k]["smallest"] or 0) for k in PARTS),
                reference=x["records"][-1],levels=x["smallest"],
                outcomes={k:z["end"] for k,z in x["trials"].items()})


if __name__=="__main__":
    submit("venture",PARTS,["boundary-plan.md","cell.py","planner.py","forward.py",
           "mark.py","test_return.py"],evaluate,review)
