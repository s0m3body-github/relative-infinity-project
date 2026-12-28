"""Check passage, return, copy price and a local recording intervention."""
from dataclasses import replace
from fractions import Fraction as F
from itertools import product

from .line import Route, optimize
from .world import check, departures, execute, transit
from .batch import plain, submit, tests
from ..retention import loan

ORDER = ((0,0),(1,1),(2,1),(2,2),(4,2),(4,4),(8,0),(8,1),(8,4),(8,8),(16,4))
GRID = list(product((F(0),F(1,8),F(1,4),F(1,2),F(1)),ORDER))
PARTS = [f"p{i}" for i in range(len(GRID))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.retrieval.test_route","foundations.agency.retention.test_return")
    z,(t,d) = GRID[int(k[1:])]
    visit = Route(t,d)
    copy = replace(visit,source="copy")
    arms = dict(skip=(visit,"skip"),visit=(visit,"optional"),sent=(visit,"force"),
                extra=(replace(visit,fee=2),"optional"),replay=(replace(visit,source="replay"),"optional"),
                lossy=(replace(visit,s=F(255,256)),"optional"),
                copy=(copy,"optional"),fast=(replace(copy,retention=F(7,8)),"optional"),
                priced=(replace(copy,write=1),"optional"))
    if d:
        arms["late"] = (replace(visit,budget=2*d-1),"force")
    flags,values = [],{}
    for name,(path,mode) in arms.items():
        w = optimize(z,path,mode)
        flags.extend([name,f] for f in check(w,z,path))
        values[name] = execute(w,z,path)
        if name=="visit":
            policy = w
    old = loan.optimize(z,visit.p,F(15,16)**(t+d),price="optional")
    score = {name:v["score"] for name,v in values.items()}
    if score["visit"]!=old["score"] or score["copy"]<score["visit"]:
        flags.append("equivalent age")
    if not score["copy"]>=score["fast"] or not score["visit"]>=score["lossy"]>=score["skip"]:
        flags.append("access")
    if values["extra"]["paid"] or values["replay"]["paid"] or score.get("late",0)!=0:
        flags.append("price or replay")
    retained = replace(visit,destructive=False)
    if execute(policy,z,retained)["score"]!=score["visit"]:
        flags.append("first read")
    later = []
    for path in (visit,retained):
        # A separate observer at the site inspects the switch after contact.
        later.append(sum(n*(1-2*(left^0)) for (*_,left),n in departures(path,0).items()))
    if later!=[0,visit.response]:
        flags.append("backreaction")
    return plain(dict(flags=flags,z=z,t=t,d=d,arms=values,visit=policy,later=later,
                      transit=transit(arms["lossy"][0])))


def review(rows):
    flags = [k for k in PARTS if rows[k]["flags"]]
    def beats(a,b):
        return [k for k in PARTS if F(rows[k]["arms"][a]["score"])>F(rows[k]["arms"][b]["score"])]
    pairs = [("visit","skip"),("lossy","skip"),("copy","visit"),("visit","fast"),
             ("fast","visit"),("priced","skip"),("visit","priced"),("sent","skip")]
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(PARTS),
                strict={a+" over "+b:beats(a,b) for a,b in pairs})


if __name__=="__main__":
    submit("tracepath",PARTS,["test_route.py","../retention/test_return.py"],evaluate,review)
