"""Exhaustive visible laws. Keep independent and correlated preparations separate."""
from collections import Counter
from math import comb
from pathlib import Path
from . import patch as p, mark as m
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-mark"
FILES = [*(D/x for x in ("__init__.py","traffic.py","traffic.json","patch.py","mark.py",
                         "mark-plan.md","test_mark.py","test_traffic.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
CHUNKS = {5:1,6:1,7:4,8:64}
MODES = ("idle","flip","stamp","broken")
WIDTHS = (9,16,23,32,64,256,1024)
PARTS = ["tests",*(f"full-{n}-{j}" for n in CHUNKS for j in range(CHUNKS[n])),
         "law-5","law-6",*(f"wide-{n}" for n in WIDTHS)]


def full(n,chunk):
    width = (1<<p.cells(n))//CHUNKS[n]
    r = n-4
    block = (1<<r)-1
    hist = {k:[0]*(r+1) for k in MODES}
    for word in range(chunk*width,(chunk+1)*width):
        rows = p.unpack(n,word)
        raw,tag = rows[2]>>2,rows[0]>>4
        expected = [raw,raw^block,tag,(tag&~1)|(raw&1)]
        for mode,goal in zip(MODES,expected):
            seen,score = m.experiment(n,rows,mode)
            if (seen!=rows[:2]+[goal<<2]+rows[3:] or score!=r-(tag^goal).bit_count()):
                return dict(flags=[(mode,word)])
            hist[mode][score] += 1
    return dict(flags=[],hist=hist,total=width)


def law(n):
    # Explicitly enumerate a fresh XOR at every later delivery. A second version
    # stores these bits ahead of time. Neither input reaches the counter directly.
    fresh,stored,stamped = Counter(),Counter(),Counter()
    width = p.cells(n)
    trials = 1<<width
    for word in range(trials):
        rows = p.unpack(n,word)
        path,_ = m.experiment(n,rows,"stamp")
        stamped[tuple(path)] += 1
        for tape in range(1<<(width-n)):
            noise = p.unpack(n,tape<<n)
            observed,score = m.experiment(n,rows,"stamp",mask=noise[2]>>2)
            observed[1] ^= noise[1]
            fresh[tuple(observed)] += 1
            stored[tuple(x^y for x,y in zip(path,noise))] += 1
            if score!=n-4-(noise[2]>>2).bit_count():
                return dict(flags=["tag"])
    reps = 1<<(width-n)
    distance = sum(abs(count-reps*stamped[w]) for w,count in fresh.items())
    ok = (fresh==stored and len(fresh)==trials and set(fresh.values())=={reps}
          and distance*(1<<(n-4))==2*reps*trials*((1<<(n-4))-1))
    return dict(flags=[] if ok else ["law"],histories=trials,noise_words=reps,
                tagged_support=len(stamped),l1_counts=distance)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_mark",__package__+".test_traffic")
    kind,*items = part.split("-")
    n = int(items[0])
    if kind=="full":
        return full(n,int(items[1]))
    if kind=="law":
        return law(n)
    rows = [((1<<n)-1)]+[0]*((n-1)//2)
    scores = [m.experiment(n,rows,k,all_ticks=False)[1] for k in MODES]
    return dict(flags=[] if scores==[0,n-4,n-4,n-5] else ["delivery"],
                matches=scores,slots=n-4,arrival=n-3)


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    result = {}
    for n in CHUNKS:
        hist = [v["hist"] for k,v in rows.items() if k.startswith(f"full-{n}-") and "hist" in v]
        r = n-4
        count = 1<<p.cells(n)
        row = {mode:list(map(sum,zip(*(v[mode] for v in hist)))) for mode in MODES}
        if (row["idle"]!=[comb(r,j)*(count>>r) for j in range(r+1)]
                or row["idle"]!=row["flip"] or row["stamp"]!=[0]*r+[count]
                or row["broken"]!=[0]*(r-1)+[count//2]*2):
            flags.append(["binomial",n])
        result[str(n)] = row
    return dict(flags=flags,tests=rows["tests"]["tests"],frequencies=result,
                cases=sum(v.get("total",0) for v in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
