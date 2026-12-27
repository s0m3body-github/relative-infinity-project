"""Check actual propagation against a separate endpoint law and feedback counts."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import json
from . import carrier as c, search as s, identify as a
from .. import traffic
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-carrier"
FILES = [*(D/x for x in ("__init__.py","protocol.md","carrier-plan.md","carrier-plan-push.json",
                         "identify.py","search.py","identify.json","search.json","carrier.py",
                         "test_carrier.py","test_search.py","test_identify.py")),
         traffic.__file__,traffic.__file__.replace("traffic.py","test_traffic.py"),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests",*(f"{mode}-{p}-{r}" for mode in ("contact","train") for p in c.PATHS
                   for r in range(3)),*(f"hold-{m}-{w}" for m in (4,16,64) for w in range(4))]


def contact(path,r):
    flags = []
    size = 0
    hits = Counter()
    for port,x,z,h,b,u,w in product(range(3),range(8),range(8),*(range(2),)*4):
        rec = c.fly(3,port,r,x,z,h,b,path,side=u,write=bool(w),guess=h)
        tap = ((x if w else z)>>port)&1
        raw = z>>r&1
        if port==r and path!="old":
            raw = tap^(b if path in ("line","fork","leak") else 0)
        if path in ("late","hidden"):
            raw = u
        expected = c.Receipt(tap,tap^h^b,raw^h,tap^b^raw^h,(2,4,8))
        if rec!=expected:
            flags.append([port,x,z,h,b,u,w])
            break
        if port==r:
            hits[f"{w}-{b}"] += rec.sign==h
        size += 1
    args = (3,r,r,0,7,0,1,path)
    broken = c.fly(*args,broken=True)
    flipped = c.fly(*args,fault=True)
    if broken.prediction is not None or broken.sign is not None or flipped.sign==c.fly(*args).sign:
        flags.append("receiver")
    return dict(flags=flags,records=size,hits=dict(hits))


def train(path,r):
    # Enumerate physical contacts, propagate multiplicity through local states.
    # No numerical sampling of innovations. A full branch is a prewritten tape.
    h = r&1
    flags = []
    out = {}
    for private in (0,1):
        outcomes = {}
        for port in range(3):
            hist = Counter()
            for z,b,u in product(range(8),range(1+private),range(2)):
                reply = c.fly(3,port,r,0,z,h,b,path,side=u)
                hist[reply.sign] += 1
            outcomes[port] = hist
        den = 16*(1+private)
        live = Counter({(0,None):1})
        timeline = []
        actual = path not in ("late","hidden") and (not private or path in ("line","fork","leak"))
        for t in range(21):
            possible = F(sum(live.values()),den**t)
            expect = F(1) if actual else 1-a.before(3,t)
            if possible!=expect:
                flags.append([private,t,"compatibility"])
            joint = sum(weight for (port,first),weight in live.items()
                        if port==r and (0 if first is None else first)==h)
            # Held-out prediction, using one fresh bit from the reported port.
            # fair fallback sign when no signed observation is available.
            wins = sum(weight*(den if first is None else 2*outcomes[port][first])
                       for (port,first),weight in live.items())
            success = F(wins,2*den**t*den)
            reference = (1+a.before(r,t-1))/2 if actual else possible/2
            if success!=reference:
                flags.append([private,t,"new reading"])
            if t in (0,3,7,11,20):
                timeline.append([t,str(possible),str(F(joint,den**t)),str(success)])
            future = Counter()
            for (port,first),weight in live.items():
                for sign,count in outcomes[port].items():
                    observer = a.Name(3)
                    observer.index,observer.first = port,first
                    observer.hear(sign)
                    if observer.port is not None:
                        future[observer.index,observer.first] += weight*count
            live = future
        out[str(private)] = timeline
    return dict(flags=flags,series=out)


def hold(m,j):
    # Withhold the address and polarity. Construct an adverse order where
    # every wrong port has a contradiction on the second visit.
    t = json.loads((D/"identify.json").read_text())["results"][f"cost-{m}"]["first"][1]
    r = (0,m//3,m//2,m-1)[j]
    flags = []
    for pole in (0,1):
        agent = a.Name(m)
        for i in range(t):
            port = agent.port
            b = (i//2)&1
            z = ((i&1)^b)<<port if port!=r else (i&1)<<r
            ret = c.fly(m,port,r,0,z,pole,b,"line")
            agent.hear(ret.sign)
        port,guess = agent.report()
        if (port,guess)!=(r,pole):
            flags.append([pole,"address"])
        for last,b in product((0,1),repeat=2):
            ret = c.fly(m,port,r,0,last<<r,pole,b,"line",guess=guess)
            if ret.prediction!=ret.display:
                flags.append([pole,"holdout"])
    return dict(flags=flags,m=m,r=r,rounds=t,forecasts=8)


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("carrier","identify","search")],
                     traffic.__package__+".test_traffic")
    kind,tag,arg = part.split("-")
    if kind=="hold":
        return hold(int(tag),int(arg))
    return (contact if kind=="contact" else train)(tag,int(arg))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    for r in range(3):
        for kind in ("contact","train"):
            for p,q in (("late","hidden"),("line","leak"),("line","fork")):
                if rows[f"{kind}-{p}-{r}"]!=rows[f"{kind}-{q}-{r}"]:
                    flags.append([kind,r,p,q])
    return dict(flags=flags,tests=rows["tests"]["tests"],
                records=sum(v.get("records",0) for v in rows.values()),
                forecasts=sum(v.get("forecasts",0) for v in rows.values()),
                at20={p:[rows[f"train-{p}-2"]["series"][str(b)][-1] for b in (0,1)]
                      for p in c.PATHS})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
