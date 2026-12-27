"""Compare moving replay with the static register lower and upper bounds."""
from pathlib import Path
import json
from . import patch as p, traffic as t
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-traffic"
FILES = [*(D/x for x in ("__init__.py","patch.py","patch.json","traffic-plan.md",
                         "traffic.py","test_traffic.py","address.py","test_address.py",
                         "test_patch.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
CHUNKS = {**{i:1 for i in range(1,7)},7:4,8:32}
WIDTHS = (9,15,16,17,31,32,63,64,127,128,255,256,257,511,512,513,1024)
PARTS = ["tests","break",*(f"full-{n}-{j}" for n in CHUNKS for j in range(CHUNKS[n])),
         *(f"witness-{n}" for n in WIDTHS)]


def evaluate(part):
    if part=="tests":
        return tests(*[__package__+".test_"+k for k in ("traffic","patch","address")])
    if part=="break":
        source = t.prepare(5,[0,0,4])
        size = t.space(5)
        def last(state, broken):
            first = t.move(size,state)
            if broken:
                first = [x&((1<<(t.cost(size)-1))-1) for x in first]
            return t.move(size,first)[2]&1
        stripped = source.copy()
        stripped[4] &= ~2
        readings = [last(source,False),last(stripped,False),last(source,True)]
        return dict(readings=readings,flags=[] if readings==[1,0,0] else ["routing"])
    kind,*args = part.split("-")
    n = int(args[0])
    flags = []
    if kind=="witness":
        rows = [sum(((i*i+t+7*i*t)%13<5)<<i for i in range(n)) for t in range((n+1)//2)]
        control = t.inspect(n,rows)
        changed = t.inspect(n,rows,True)
        if control!=changed or control[0]!=p.cells(n):
            flags.append("outside")
        return dict(n=n,lower=(p.cells(n)+n-1)//n,stationary=(n+1)//2,
                    bits=t.cost(t.space(n)),peak=control[1],payload=control[0],flags=flags)
    width = (1<<p.cells(n))//CHUNKS[n]
    j = int(args[1])
    for word in range(j*width,(j+1)*width):
        rows = p.unpack(n,word)
        if t.inspect(n,rows,word%2)[0]!=p.cells(n):
            flags.append(word)
            break
    return dict(total=width,flags=flags)


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    data = json.loads((D/"patch.json").read_text())
    total = sum(v.get("total",0) for v in rows.values())
    if total!=data["audit"]["histories"]:
        flags.append("incomplete")
    widths = {str(n):rows[f"witness-{n}"] for n in WIDTHS}
    for key,v in widths.items():
        prev = data["results"]["fit-"+key]["bounds"]["fixed"]
        if (v["lower"]!=prev["lower"] or v["stationary"]!=prev["bits"]
                or v["bits"]<v["lower"]):
            flags.append(["compare",key])
    return dict(flags=flags,tests=rows["tests"]["tests"],histories=total,
                adverse=rows["break"]["readings"],widths=widths)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
