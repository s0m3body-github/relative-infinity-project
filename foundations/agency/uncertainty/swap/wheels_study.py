"""Verify the finite private-register bound under feedback and local contacts."""
from collections import Counter
from functools import lru_cache
from itertools import product
from math import prod
from pathlib import Path
import json
from . import wheels as w, orbitshift as o, quiz as q
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-wheels"
FILES = [*(D/y for y in ("__init__.py","quiz-plan.md","orbitshift.py","quiz.py","quiz.json",
                          "wheels-plan.md","wheels-plan-push.json","wheels.py","test_wheels.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
SIZES = (16,100,128,256)
RINGS = (5,7,11,13,17,19)
PARTS = ["tests",*(f"price-{m}-{s}" for m in RINGS for s in SIZES),
         *(f"game-{s}-{n}" for s in SIZES for n in (1,2,3,4)),*(f"gate-{m}" for m in RINGS)]


def game(size,n):
    flags = []
    examples = 0
    # Assigning each seed to one complete transcript gives a direct check.
    for sizes in product(range(1,6),repeat=n):
        summary = Counter()
        success = Counter()
        for s in range(size):
            pattern,end = w.write(s,sizes)
            summary[pattern] += 1
            if end==0:
                success[pattern] += 1
        if sum(success.values())!=min(size,prod(sizes)) or max(success.values())!=1:
            flags.append(list(sizes))
        examples += size

    # The rival picks a radix then an accepted answer after any previous
    # success. Leaking the first digit lets it choose an answer on each branch.
    @lru_cache(None)
    def optimum(live,left,leak,check):
        if not live:
            return 0
        if not left:
            return live.count(0) if check else len(live)
        best = 0
        for k in (2,3,4,5):
            children = [tuple(s//k for s in live if s%k==j) for j in range(k)]
            values = [optimum(t,left-1,False,check) for t in children]
            best = max(best,sum(values) if leak else max(values))
        return best
    protected,leaked,unchecked = [optimum(tuple(range(size)),n,l,c)
                                  for l,c in ((False,True),(True,True),(False,False))]
    if (protected,leaked,unchecked)!=(1,5,(size+(1<<n)-1)//(1<<n)):
        flags.append("adaptive")
    return dict(flags=flags,examples=examples,protected=protected,leak=leaked,unchecked=unchecked)


def gate(m):
    # The score receives retained records and secret digits only. The physical
    # choice changes the local wiring before the second word is admitted.
    flags = []
    trials = 0
    for mode in ("clean","mirror","damage"):
        starts = [s%(1<<m) for s in (11,43,173)]
        menus = [q.design(x,m,mode) for x in starts]
        sizes = tuple(map(len,menus))
        counters = Counter()
        for initial in range(128):
            s = initial
            record = []
            for t,(x,menu) in enumerate(zip(starts,menus)):
                s,i = divmod(s,len(menu))
                gates = o.compile_line(q.wire(m,menu[i]))
                moved = o.rotate(x,m,(t+1)%m)
                if mode=="mirror" and t%2:
                    moved = o.permute(moved,tuple(reversed(range(m))))
                y = o.route(moved,gates)
                if mode=="damage":
                    y ^= 1<<(t%m)
                j = q.receive(x,y,m,menu,mode)
                trials += 1
                if j!=i:
                    flags.append([mode,t,i])
                record.append(j)
            if not s:
                counters[tuple(record)] += 1
        if len(counters)!=min(128,prod(sizes)) or max(counters.values())!=1:
            flags.append("accepted set")
    return dict(flags=flags,trials=trials)


def price(m,s):
    data = json.loads((D/"quiz.json").read_bytes())["audit"]["rings"][str(m)]
    flags = []
    rows = {}
    for key,record in data.items():
        hist = {int(k):v for k,v in record["sizes"].items()}
        if sum(hist.values())!=1<<m:
            flags.append("missing first words")
        new = rows[key] = w.price(hist,s)
        old = record["limit"]
        if s==128 and old and (not new or new["blocks"]>old["blocks"]):
            flags.append("worse")
        if new and not new["miss"]<=.01<new["prior"]:
            flags.append("border")
    return dict(flags=flags,limits=rows)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_wheels")
    kind,*args = part.split("-")
    return {"gate":gate,"game":game,"price":price}[kind](*map(int,args))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {str(m):rows[f"price-{m}-128"]["limits"] for m in RINGS}
    # A failed prospective prediction is retained as a scientific flag.
    if report["19"]["clean"]["blocks"]!=2:
        flags.append("two blocks")
    return dict(flags=flags,tests=rows["tests"]["tests"],seeds=report,
                decisions=sum(r.get("examples",0) for r in rows.values()),
                flights=sum(r.get("trials",0) for r in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
