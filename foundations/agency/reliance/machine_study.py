"""Run finite tables on physical contacts and isolate the consequences of each write."""
from fractions import Fraction as F
import json
from pathlib import Path

from .batch import plain, submit, tests
from .channel import CORRECT, EVENT
from .gate import challenge, permitted
from .machine import compile_rack, play
from .plans import Planner

HORIZONS = range(12,21)
PARTS = [f"{kind}{h}" for h in HORIZONS for kind in "svabc"]


def drift(h,kind):
    prior = json.loads(Path(__file__).with_name("portlife.json").read_text())
    row = next(r for r in prior["audit"]["brackets"] if r["h"]==h)
    results = prior["results"]
    a,b = F(results[f"e{h}"]["hi"]),F(results[f"j{h}"]["lo"])
    return dict(s=F(0),v=F(row["point"]),a=(3*a+b)/4,b=(a+b)/2,c=(a+3*b)/4)[kind]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.reliance.test_machine","foundations.agency.reliance.test_gate")
    h = int(k[1:])
    w = drift(h,k[0])
    flags = []
    passive = F(7,8)**h
    plan,blind = Planner(w,True),Planner(w,False)
    rows = compile_rack(plan,h)
    forgotten = compile_rack(blind,h)
    real = play(rows,w)
    a = real["live"]
    e = play(forgotten,w)["live"]
    if not a==plan.value(h,3*h)>e==blind.value(h,3*h)>=passive:
        flags.append("verification")
    if w and e!=passive:
        flags.append("blind")
    if any(m!=j for level in forgotten for _,_,m,j in level):
        flags.append("movement leak")
    if (real!=play(rows,w,preset=True) or real!=play(rows,w,flip=True)
        or real["fuel"]>3*h):
        flags.append("forward")
    replay = play(rows,w,matched=real["law"])
    if replay["live"]>e or replay["upper"]>=a:
        flags.append("replay")
    damage,critical = [],[]
    probe = challenge(rows,w,e,passive)
    for t,law in enumerate(real["law"]):
        inject = [None]*h
        inject[t] = law
        part = play(rows,w,matched=inject)
        if part["live"]>a:
            flags.append(["counterexample",t])
        if t+1 in probe["necessary"] and part["live"]>passive:
            flags.append(["missing cut",t])
        damage.append([float(a-part["upper"]),float(a-part["live"])])
        if part["upper"]<passive:
            critical.append(t+1)
    earlier = play(rows,max(0,w-F(1,10000)))["live"]
    later = play(rows,w+F(1,10000))["live"]
    return plain(dict(flags=flags,h=h,w=w,rows=rows,erased=forgotten,score=a,probe=probe,
                      passive=passive,survivors=e,gain=float(a-e),width=max(map(len,rows)),
                      policy_size=sum(map(len,rows)),fuel=real["fuel"],mean_fuel=float(real["fuel"]),
                      live=float(a),wait=float(passive),birth_gain=float(EVENT*CORRECT*(a-e)),
                      receipt=EVENT*CORRECT*a,upper=replay["upper"],lower=replay["live"],
                      replay=float(replay["live"]),damage=damage,critical=critical,
                      drift_down=float(earlier-passive),drift_up=float(later-passive),
                      exact_up=later-passive))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    points = {}
    for h in HORIZONS:
        z = rows[f"v{h}"]
        points[h] = {k:z[k] for k in ("w","gain","birth_gain","width","policy_size",
                      "mean_fuel","live","wait","replay","critical","drift_up")}
        points[h].update({k:z["probe"][k] for k in ("sufficient","necessary","bonus","tolerated")})
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),points=points,
                above=[k for k in PARTS if permitted(rows[k]["exact_up"])])


if __name__=="__main__":
    submit("portmind",PARTS,["fair-plan.md","portlife.json","plans.py","machine.py","edge.py",
                             "test_machine.py","gate.py","test_gate.py"],evaluate,review)
