"""Distal message routing, online response, memory faults and a mechanical target."""
from fractions import Fraction as F
from itertools import product
from math import comb
from . import decision_study as parent, meter as m, decision as d, receiver as r
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = parent.D
NAME = "agency-striker"
FILES = [*parent.FILES,parent.__file__,D/"meter.json",D/"decision.json",
         D/"receiver-plan.md",D/"receiver-plan-push.json",D/"test_receiver.py",D/"receiver.py",
         r.barrier.__file__,f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
GRID = (F(0),F(1,1000),F(1,200),F(1,100),F(1,50),F(1,20),F(1,10),F(1,2))
PARTS = ["tests","route",*(f"{tag}{i}" for tag,n in
         (("t",16),("m",8),("q",8),("d",8),("c",8),("v",8)) for i in range(n))]
P = F(1,100)


def route():
    # Exhaust all local meter pair outcomes and verify their routing.
    payouts = []
    for x,y in product((1,-1),repeat=2):
        ways = list(m.joint(x,y))
        j = (1-x)+(1-y)//2
        for hop in (1,2,3):
            assert all(r.bus(local,hop)==(j,8*hop) for local in ways)
        payouts.extend(ways)
    assert len(set(payouts))==256
    return dict(flags=[],pairs=len(payouts),classes=r.classes(),
                early=r.shuttle(payouts[0][0]),late=r.shuttle(payouts[-1][1],3))


def act(i):
    # For each physical input word integrate the actual two-body output of
    # the receiver. The independent score only sees the result after separation.
    rows = []
    error = 0.
    grid = list(d.weights(P,4))[i::16]
    for word,a,b in grid:
        # Use a nontrivial local realization for each slot. All other
        # realizations have exactly the same receiver state by route().
        messages = [list(m.joint(1-2*(z>>1),1-2*(z&1)))[(i+19*j)%64] for j,z in enumerate(word)]
        received = tuple(r.bus(l)[0] for l in messages)
        assert word==received
        outputs = []
        for short in (False,True):
            bit,path = r.walk(received,short)
            motion = r.strike(bit,1.,.04)
            outputs.append(int(motion["target"]>.5))
            error = max(error,motion["error"])
        after,paid = r.delayed(received)
        assert outputs[0]==after==int(a>b)
        assert outputs[1]==int(all(z<2 for z in word))
        assert not r.walk(received,hop=3)[0]
        assert r.walk(received,hop=2)[0]==outputs[0]
        rows.append(["".join(map(str,word)),*outputs,paid])
    return dict(flags=[] if error<1e-8 else ["motion"],table=rows,error=error)


def cost(k,t):
    # Compare one physical defect at a time. Corrupted signs are ordinary
    # binary errors, independent across positions with probability t.
    n = {"m":6,"q":4,"d":8}[k]
    table = [F(0)]*(n+1)
    counts = [0]*(n+1)
    for word,a,b in d.weights(P,4):
        for j in range(1<<n):
            if k=="m":
                accept = r.walk(word,damage=j)[0]
            elif k=="q":
                accept = r.delayed(word,noise=j)[0]
            else:
                accept = r.walk(word,disturb=j)[0]
            if accept:
                counts[j.bit_count()] += 1
        for i,c in enumerate(counts):
            table[i] += (a*c+b*(comb(n,i)-c))/2
            counts[i] = 0
    score = sum(x*t**i*(1-t)**(n-i) for i,x in enumerate(table))
    return dict(flags=[],fault=k,prob=float(t),success=float(score),
                coefficients=[float(x) for x in table])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_receiver")
    if part=="route":
        return route()
    k,i = part[0],int(part[1:])
    if k=="t":
        return act(i)
    if k=="v":
        data = [r.strike(i%2,(.8,1.,1.5,1.8)[i//2],s) for s in (.15,.04,.01)]
        return dict(flags=[] if max(x["error"] for x in data)<1e-8 else ["collision"],data=data)
    if k=="c":
        # Miscalibration at a fixed controller. No adaptation from a true label.
        exact,short,frozen,_ = d.locked(GRID[i],4,F(0))
        return dict(flags=[],p=float(GRID[i]),optimal=float(exact),short=float(short),frozen=float(frozen))
    return cost(k,GRID[i])


def review(rows):
    flags = [k for k,x in rows.items() if x["flags"]]
    trials = {key:(a,b,len(requests)) for k,y in rows.items() if k.startswith("t") and k!="tests"
              for key,a,b,requests in y["table"]}
    assert len(trials)==256
    scores = [F(0),F(0)]
    issued = [F(0),F(0)]
    destructive = F(0)
    for word,x,y in d.weights(P,4):
        result = trials["".join(map(str,word))]
        for i in range(2):
            scores[i] += (x if result[i] else y)/2
            issued[i] += (x,y)[i]*result[-1]
        destructive += sum(x if r.delayed(word,j,True)[0] else y for j in range(16))/32
    assert tuple(scores)==d.values(P,4)
    baseline = float(scores[0])
    table = {}
    for k in ("m","q","d","c"):
        samples = [rows[f"{k}{i}"] for i in range(len(GRID))]
        table[k] = [s.get("success",s.get("frozen")) for s in samples]
        if k!="c" and abs(table[k][0]-baseline)>1e-10:
            flags.append("cost")
    return dict(flags=flags,tests=rows["tests"]["tests"],success=list(map(float,scores)),
                destructive=float(destructive),classes=rows["route"]["classes"],
                requests=list(map(float,issued)),mean_requests=float(sum(issued)/2),costs=table,
                worst=max(z["error"] for k,v in rows.items() if k[0]=="v" for z in v["data"]))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
