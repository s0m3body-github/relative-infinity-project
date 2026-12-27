"""Test the two prediction contracts at the same physical error rate."""
from . import returning as r, joint_study as parent
from ..swap import wheels_study as w
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-returning"
FILES = [*parent.FILES,parent.__file__,*w.FILES,w.__file__,
        *(D/y for y in ("return-plan.md","return-plan-push.json","returning.py","test_returning.py")),
        f"rip_queue/studies/{NAME}.json",
        *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","settings",*(f"{i}-{t}" for i in range(4) for t in range(1,11))]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_returning")
    if part=="settings":
        return dict(flags=[],**r.responses())
    i,t = map(int,part.split("-"))
    summary = r.pick(i,t)
    if summary is None:
        return dict(flags=[] if t<4 else ["missing"],empty=True)
    worst = 0.
    for which in ("initial","final"):
        row = summary[which]
        data = []
        for rate in (0.,.001,.01,.5):
            expected = [(1-2*rate)**n for n in row["counts"]]
            for sign in (-1,1):
                obs = r.dense(i,row["taps"],rate,sign)
                worst = max(worst,max(abs(y-x) for x,y in zip(expected,obs)))
            data.append([rate,*[(1+p)/2 for p in expected],((1+expected[-1])/2)**7])
        row["table"] = data
    return dict(flags=[] if worst<1e-10 and t>=4 else ["agreement"],error=worst,**summary)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for i in range(4):
        frontier = []
        for t in range(4,11):
            result = rows[f"{i}-{t}"]
            first,last = result["initial"],result["final"]
            pair = first["counts"][0],last["counts"][2]
            if frontier and (pair[0]>frontier[-1][0] or pair[1]>frontier[-1][1]):
                flags.append([i,t])
            frontier.append(pair)
        report[str(i)] = frontier
    return dict(flags=flags,tests=rows["tests"]["tests"],settings=rows["settings"],
                frontiers=report,worst=max(y.get("error",0.) for y in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
