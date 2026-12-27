"""Check both sides of the time and private supply bound."""
from fractions import Fraction as F
import json
from pathlib import Path
from . import capacity as p, carrier as c
from .. import traffic
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-budget"
FILES = [*(D/x for x in ("__init__.py","capacity-plan.md","capacity-plan-push.json","protocol.md",
                         "carrier.py","carrier.json","test_carrier.py","capacity.py",
                         "test_capacity.py","search.json")),
         traffic.__file__,f"rip_queue/studies/{NAME}.json",
         f"rip_queue/recipes/{NAME}-run.json",f"rip_queue/recipes/{NAME}-score.json"]
PORTS = (1,2,3,4,8,16,32,64)
PARTS = ["tests",*(f"game-{m}-{b}" for m in range(1,5) for b in range(6)),
         *(f"split-{r}" for r in range(11)),
         *(f"meter-{m}-{b}" for m in range(1,5) for b in (0,1,3,5,7)),
         *(f"scale-{m}" for m in PORTS)]


def game(m,b):
    flags = []
    sizes = [1<<b]+([1+(1<<b)] if b else [])
    checks = 0
    for n in sizes:
        for t in range(2*m+b+4):
            observed = p.game(n,(2,)*m,t)
            bound = max(p.envelope(n,m-1),n*p.risk(m,t,t))
            if observed<bound or (n==1<<b and observed!=bound):
                flags.append([m,n,t,observed,str(bound)])
            checks += 1
    return dict(flags=flags,checks=checks,states=p.game.cache_info().currsize)


def tree(r):
    flags = []
    checks = 0
    for n in range(1,257):
        bound = p.envelope(n,r)
        observed = p.split(n,r)
        if observed<bound or (not n&(n-1) and observed!=bound):
            flags.append(n)
        for k in range(n//2+1):
            if p.envelope(n-k,r)+p.envelope(k,r-1)<bound:
                raise ArithmeticError((r,n,k))
            checks += 1
    return dict(flags=flags,splits=checks)


def trial(m,b,seed,leak,mode):
    """The rival sets the polarity of a separate zero line before seeing
    the current private setting. Its tables can use earlier settings."""
    live = []
    agent = p.Meter(m,b)
    position = 0
    bits = iter([(seed>>i)&1 for i in range(b)])
    known = seed & ((1<<leak)-1)
    first = None
    for _ in range(m+b+4):
        live.append(agent.port<m)
        if agent.port==m:
            continue
        spend = agent.draw
        early = (first or 0) ^ ((known>>position)&1 if spend else 0)
        if spend:
            setting = next(bits) if mode=="draw" else (seed>>position)&1
            position += 1
        else:
            setting = 0
        # The nominated port has zero preview and the early source ships
        # the chosen commitment via a distinct copy leaving before the mask.
        sign = c.fly(m,agent.port,0,0,0,early,setting,"early").sign
        agent.observe(sign)
        first = sign if first is None else first if sign==first else None
    return live


def meter(m,b):
    flags = []
    laws = {}
    for leak in sorted({0,b//2,b}):
        rows = [trial(m,b,seed,leak,"stored") for seed in range(1<<b)]
        if not leak:
            for seed,r in enumerate(rows):
                if trial(m,b,seed,0,"draw")!=r:
                    flags.append(["draw",seed])
        law = [F(sum(col),len(rows)) for col in zip(*rows)]
        if any(v!=p.risk(m,b-leak,t) for t,v in enumerate(law) if t>=m+b):
            flags.append(["plateau",leak])
        if not leak and any(v!=p.risk(m,b,t) for t,v in enumerate(law)):
            flags.append("deadline")
        laws[str(leak)] = list(map(str,law))
    return dict(flags=flags,laws=laws,preparations=1<<b)


def scale(m):
    t = json.loads((D/"search.json").read_text())["results"][f"law-{m}-0"]["first"]
    b = t-m
    grid = (p.risk(m,b,t),p.risk(m,b-1,t+10000),p.risk(m,b+100,t-1))
    flags = [] if 100*grid[0]<=1 and 100*min(grid[1:])>1 else ["boundary"]
    return dict(flags=flags,bits=b,deadline=t,probability=list(map(str,grid)))


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_capacity",__package__+".test_carrier")
    key,*args = part.split("-")
    return {"game":game,"split":tree,"meter":meter,"scale":scale}[key](*map(int,args))


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    return dict(flags=flags,tests=rows["tests"]["tests"],
                totals={key:sum(v.get(key,0) for v in rows.values())
                        for key in ("checks","splits","preparations")},
                minimum={str(m):rows[f"scale-{m}"]["bits"] for m in PORTS})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
