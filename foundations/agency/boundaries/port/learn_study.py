"""Exhaustive hidden-state testing and independent feasible-prefix comparison."""
from itertools import product
from pathlib import Path
from . import wire as w, learn as l
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-learn"
FILES = [*(D / p for p in ["protocol.md","test_learn.py","learn.py","wire.py","wire.json"]),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
KINDS = ("arms","through")
SIZES = (4,6,8,10,12,16,30,32,62,64,126,128,256,512)
PARTS = ["tests","catalogue","adversary"]+[f"{g}-{n}" for g,n in product(KINDS,SIZES)]


def columns(bits):
    # Every binary word in a separate lane. No data-dependent inter-lane operations.
    if not 3<=bits<=22:
        raise ValueError(bits)
    nbytes = 1<<(bits-3)
    for j in range(bits):
        if j<3:
            raw = bytes([(170,204,240)[j]])*nbytes
        else:
            block = 1<<(j-3)
            raw = (bytes(block)+bytes([255])*block)*(nbytes//(2*block))
        yield int.from_bytes(raw,"little")


def catalogue():
    # Build reachable streams independently by spanning site impulse columns.
    errors = []
    sizes = {}
    for kind,n in product(KINDS,(4,6,8)):
        layer = w.basis(kind,n)
        observed = w.circuit(w.World(kind,n,1,layer),[w.ZERO]*n)
        reached = {0}
        for j in range(2*w.width(kind,n)):
            z = sum(((v>>j)&1)<<i for i,v in enumerate(y for pair in observed for y in pair))
            reached |= {b^z for b in reached}
        for length in range(n+1):
            actual = {z&((1<<(2*length))-1) for z in reached}
            for z in range(1<<(2*length)):
                word = [((z>>(2*t))&1,(z>>(2*t+1))&1) for t in range(length)]
                if l.permits(kind,n,word)!=(z in actual):
                    errors.append([kind,n,length,z])
                    break
        sizes[f"{kind}-{n}"] = len(reached)
    examples = []
    for kind,n in product(KINDS,range(4,13,2)):
        word = w.circuit(w.World(kind,n,1),[(1,0)]+[w.ZERO]*12)
        trace = [l.candidates(12,word[:i]) for i in range(14)]
        examples.append(dict(kind=kind,n=n,sets=trace))
        if trace[-1]!=[(kind,n)] or any((kind,n) not in line for line in trace):
            errors.append([kind,n,"history"])
    return dict(preparations=sizes,quiet=examples,flags=errors)


def adversary():
    flags = []
    for length in range(2,9):
        x = tuple(columns(2*length))
        word = list(zip(x[::2],x[1::2]))
        for kind in KINDS:
            n = 2*(length+2)
            ones = (1<<(1<<(2*length)))-1
            r = w.circuit(l.longer(kind,word),[(ones,0)]+[w.ZERO]*n)
            if r[:length]!=word or r[n]!=((ones,0) if kind=="arms" else (0,ones)):
                flags.append([length,kind])
    return dict(prefixes=sum(4**i for i in range(2,9)),flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_learn",__package__+".test_wire")
    if part=="catalogue":
        return catalogue()
    if part=="adversary":
        return adversary()
    kind,size = part.split("-")
    n = int(size)
    m = w.width(kind,n)
    complete = n<=12
    if complete:
        x = tuple(columns(2*m))
        layer = x[:m],x[m:]
        count = 1<<(2*m)
    else:
        layer = w.basis(kind,n)
        count = 2*m
    ones = (1<<count)-1
    deadline = max(n,12)
    start = w.World(kind,n,1,layer)
    row = l.act(start,deadline,ones)
    inv = l.act(w.World(kind,n,1,layer),deadline,ones,invert=True)
    choice = ones if kind=="through" else 0
    history = row["past"]
    bad_before = (history[n][1]^choice).bit_count()
    checks = {
        "isolate": row["choice"]==choice and row["answer"]==choice^ones,
        "late": all(r==w.ZERO for r,_ in history[n+1:]),
        "marker": history[n][0]==(ones^choice,choice),
        "route": row["delivered"]==(0,ones) and inv["delivered"]==(ones,0),
        "false": not complete or bad_before>0,
    }
    return dict(kind=kind,n=n,complete=complete,inputs=count,wrong_one_tick_early=bad_before,
                deadline=deadline, flags=[k for k,v in checks.items() if not v])


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Missing lengths")
    trials = [r for r in rows.values() if "inputs" in r]
    return dict(tests=rows["tests"]["tests"], prefixes=rows["adversary"]["prefixes"],
                complete=sum(r["inputs"] for r in trials if r["complete"]),
                before=sum(r["wrong_one_tick_early"] for r in trials if r["complete"]),
                basis=sum(r["inputs"] for r in trials if not r["complete"]),
                flags=[k for k,r in rows.items() if r["flags"]])


if __name__=="__main__":
    run(NAME, PARTS, FILES, evaluate, review)
