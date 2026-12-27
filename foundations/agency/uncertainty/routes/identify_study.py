"""Fit nothing to the held-out action. Compare policies under a fixed contact budget."""
from fractions import Fraction as F
from itertools import combinations_with_replacement
from pathlib import Path
from . import identify as a, search as s
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-naming"
FILES = [*(D/x for x in ("__init__.py","protocol.md","identify-plan.md","identify-plan-push.json",
                         "identify.py","test_identify.py","search.py","search.json","test_search.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PORTS = (1,2,3,4,8,16,32,64)
PARTS = ["tests",*(f"cost-{i}" for i in PORTS),*(f"tree-{i}" for i in range(1,7)),
         *(f"direct-{m}-{j}" for m in range(1,8) for j in range(m)),
         *(f"fixed-{i}" for i in range(1,7))]


def cost(m):
    t = m*15+10
    fixed = a.fixed(m,t)
    time = next(i for i,v in enumerate(fixed) if 100*v>=99)
    first = []
    for k in range(3):
        lo,hi = -1,t
        while hi-lo>1:
            mid = (lo+hi)//2
            if 100*a.rates(m,mid)[k]>=99:
                hi = mid
            else:
                lo = mid
        first.append(hi)
    u = first[1]
    row = a.rates(m,u)
    flags = []
    if time<u or row[1]<fixed[u] or 100*row[1]<99:
        flags.append("deadline")
    if s.law(m,0,u)[u]!=1-a.before(m,u):
        flags.append("elimination")
    return dict(flags=flags,first=first,fixed=time,fixed_at_first=float(fixed[u]),
                rates=list(map(str,row)),wrong_if_last=str(1-(a.before(m-1,u)+a.before(m-1,u-1))/2))


def tree(m):
    cases = 0
    flags = []
    for rev in combinations_with_replacement(range(5),m):
        state = rev[::-1]
        for t in range(11):
            if a.optimum(state,t)!=a.greedy(state,t):
                flags.append([state,t])
            cases += 1
    return dict(flags=flags[:2],cases=cases,states=a.optimum.cache_info().currsize)


def fixed(m):
    table = [F(0)]*13
    for seq in combinations_with_replacement(range(13),m):
        t = sum(seq)
        if t<=12:
            table[t] = max(table[t],a.allocation(seq))
    flags = []
    for t,best in enumerate(a.fixed(m,12)):
        q,r = divmod(t,m)
        balanced = a.allocation([q]*(m-r)+[q+1]*r)
        if best!=table[t] or balanced>best or best>a.rates(m,t)[1]:
            flags.append(t)
    return dict(flags=flags,table=list(map(str,table)))


def direct(m,j):
    # The supplier alone knows j and its polarity. A new uncontaminated
    # prediction is scored against both possible labels and all input pairs.
    n = 11
    tally = [[0,0,0] for _ in range(n+1)]
    for z in range(1<<n):
        for pole in (0,1):
            r = a.Name(m)
            for t in range(n+1):
                port,guess = r.report()
                right = port==j
                row = tally[t]
                row[0] += right
                row[1] += right and guess==pole
                row[2] += sum((x^guess)==((x if right else y)^pole)
                              for x in (0,1) for y in (0,1))
                if t<n:
                    r.hear(pole if right else z>>t&1)
    rates = [[F(x,(2<<n)*(4 if k==2 else 1)) for k,x in enumerate(v)] for v in tally]
    flags = []
    for t,(route,both,prediction) in enumerate(rates):
        reached,seen = a.before(j,t),a.before(j,t-1)
        if (route,both,prediction)!=(reached,(reached+seen)/2,(1+seen)/2):
            flags.append(t)
    return dict(flags=flags,rates=[list(map(str,v)) for v in rates])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_identify",__package__+".test_search")
    key,*args = part.split("-")
    return {"cost":cost,"tree":tree,"direct":direct,"fixed":fixed}[key](*map(int,args))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    for m in range(1,8):
        for t in range(12):
            values = [rows[f"direct-{m}-{j}"]["rates"][t] for j in range(m)]
            if tuple(sum(map(F,col))/m for col in zip(*values))!=a.rates(m,t):
                flags.append(["average",m,t])
    return dict(flags=flags,tests=rows["tests"]["tests"],
                states=sum(r.get("cases",0) for r in rows.values()),
                deadlines={str(m):rows[f"cost-{m}"]["first"]+[rows[f"cost-{m}"]["fixed"]]
                           for m in PORTS})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
