"""Plan under uncertain calibration and transfer the rule to an unseen fixed gate."""
from fractions import Fraction as F
from .batch import submit,tests
from .forward import play
from .planner import Planner,STATES

PARTS = [f"g{i}" for i in range(len(STATES))]


def evaluate(k):
    if k=="tests":
        return tests(__package__+".test_gate")
    start = STATES[int(k[1:])]
    joint = Planner(6,(12,16))
    prior = (1,)*4
    known = {q:Planner(6,(q,)) for q in range(12,17)}
    flags,rows = [],[]
    for h in (7,8):
        ahead = joint.pair(*start,h,prior)
        cases = {}
        for q,oracle in known.items():
            first = oracle.pair(*start,h)
            actual = play(joint,start,h,q)
            plug = play(known[14],start,h,q)
            if max(F(actual["end"]),F(plug["end"]))>max(first):
                flags.append([h,q,"oracle"])
            cases[str(q)] = dict(informed=list(map(str,first)),test=first[1]>first[0],
                                 strict=first[0]!=first[1],joint=actual["end"],
                                 plugin=plug["end"],records=max(actual["beliefs"]))
        def expected(key):
            return sum(F(cases[q][key]) for q in ("12","16"))/2
        if expected("joint")!=max(ahead) or expected("plugin")>max(ahead):
            flags.append([h,"Bayes"])
        rows.append(dict(h=h,cases=cases,initial=list(map(str,ahead)),buy=ahead[1]>ahead[0],
                         opposed={c["test"] for c in cases.values() if c["strict"]}=={False,True},
                         extra=str(expected("joint")-expected("plugin"))))
    return dict(flags=flags,start=start,rows=rows)


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    all_rows = [(rows[k]["start"],r) for k in PARTS for r in rows[k]["rows"]]
    held = {}
    for q in ("13","14","15"):
        effects = [F(r["cases"][q]["joint"])-F(r["cases"][q]["plugin"]) for _,r in all_rows]
        held[q]=[sum(x>0 for x in effects),sum(x==0 for x in effects),sum(x<0 for x in effects)]
    return dict(flags=flags,tests=rows["tests"]["tests"],held=held,
                opposed=[[*p,r["h"]] for p,r in all_rows if r["opposed"]],
                gain=sum(F(r["extra"])>0 for _,r in all_rows),
                challenge=rows["g23"]["rows"][-1])


if __name__=="__main__":
    submit("unknown",PARTS,["boundary-plan.md","cell.py","planner.py","forward.py",
           "test_gate.py"],evaluate,review)
