"""Challenge the history criterion and replay the earlier local readings."""
from pathlib import Path
import json
from fractions import Fraction as F
from . import access as a
from quantum.energy_exchange.assembly.memory.transfer import dependence as old, handoff as h
from quantum.energy_exchange.assembly.memory.transfer import dependence_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-visits"
FILES = [*parent.FILES, parent.__file__, parent.D/"dependence.json",
         *(D/y for y in ("__init__.py","protocol.md","plan-push.json","access.py","test_access.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests","geometry",*(f"old-{j}" for j in range(len(parent.PARTS)-1)),
         *(f"scan-{i}-{j}" for i in range(4) for j in range(12))]


def replay(i):
    name = parent.PARTS[i+1]
    ref = json.loads((parent.D/"dependence.json").read_bytes())["results"][name]
    record = parent.evaluate(name)
    def same(x,y):
        if isinstance(y,dict):
            return x.keys()==y.keys() and all(same(x[k],v) for k,v in y.items())
        if isinstance(y,list):
            return len(x)==len(y) and all(same(u,v) for u,v in zip(x,y))
        return abs(x-y)<1e-12 if isinstance(y,float) else x==y
    ok = same(json.loads(json.dumps(record)),ref)
    return dict(name=name,flags=[] if ok else [name])


def scan(body,shard):
    flags = []
    counts = {x:[0,0,0] for x in "XYZ"}
    # Independently try to reverse the sign by an initial product invisible at
    # every visit. Keep all masks on which each candidate disturbance is local.
    masks = []
    for p in range(1,256):
        word = a.letters(p)
        blocked = 0
        for k in range(10):
            _,word = a.passage.push(word,a.EDGES)
            blocked |= int(word[body]!="I")<<k
        masks.append((p,blocked))
    examples = {}
    by_rank = {}
    n = 0
    for m in range(shard,1<<10,12):
        n += 1
        visits = tuple(t+1 for t in range(10) if m>>t&1)
        full = a.products(body,visits)
        plain = a.products(body,visits,True)
        rank = len(full).bit_length()-1
        by_rank[str(rank)] = by_rank.get(str(rank),0)+1
        if 1<<rank!=len(full) or not plain.keys()<=full.keys():
            flags.append(m)
        for key,x in enumerate("XYZ",1):
            obstructed = any(not m&blocked and a.anti(p,key) for p,blocked in masks)
            if obstructed==(key in full):
                flags.append([m,x])
            counts[x][0] += int(key in full)
            counts[x][1] += int(key in plain)
            counts[x][2] += int(key in full and key not in plain)
            if key in full and key not in plain:
                example = full[key]
                if x not in examples or (len(example),example)<(len(examples[x]),examples[x]):
                    examples[x] = example
    return dict(flags=flags,n=n,counts=counts,examples=examples,ranks=by_rank)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_access",old.__package__+".test_dependence",
                     old.__package__+".test_handoff")
    if part=="geometry":
        contact = list(map(tuple,old.EDGES))
        radius = h.margin()[0]
        flags = [] if tuple(contact)==a.EDGES and len(contact)==13 and radius==F(1,56) else ["geometry"]
        axes = h.axes()
        if axes["axes"]!=json.loads((parent.D/"handoff.json").read_bytes())["audit"]["axes"]:
            flags.append("phases")
        return dict(flags=flags,radius=str(radius),contacts=contact,error=axes["error"])
    kind,*items = part.split("-")
    return (replay if kind=="old" else scan)(*map(int,items))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    report = {}
    for i in range(4):
        series = [rows[f"scan-{i}-{j}"] for j in range(12)]
        lines = {}
        for axis in "XYZ":
            record = {}
            for plain in (False,True):
                for t in range(1,11):
                    seq = a.solve(i,tuple(range(1,t+1)),axis,plain)
                    if seq:
                        record["read" if plain else "general"] = seq
                        if not plain:
                            record["circuit"] = a.operations(i,seq)
                            record["before"] = a.hidden_alternative(i,tuple(range(1,t)),axis)
                            if not record["before"]:
                                flags.append(["early",i,axis])
                        break
            record["counts"] = [sum(r["counts"][axis][k] for r in series) for k in range(3)]
            examples = [r["examples"][axis] for r in series if axis in r["examples"]]
            if examples:
                record["separation"] = min(examples,key=lambda y:(len(y),y))
            lines[axis] = record
        report[str(i)] = lines
    return dict(flags=flags,tests=rows["tests"]["tests"],prior=len(parent.PARTS)-1,
                masks=sum(r.get("n",0) for r in rows.values()),access=report)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
