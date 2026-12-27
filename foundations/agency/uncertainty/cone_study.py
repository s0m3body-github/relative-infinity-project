"""Independent counts, physical reach and imperfect preparation."""
from pathlib import Path
from . import cone as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-cones"
FILES = [*(D/x for x in ("__init__.py","protocol.md","plan-push.json","cone.py","test_cone.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
CHUNKS = {**{i:1 for i in range(1,7)},7:4,8:32}
WAVES = [3,4,5,6,7,8,9,10,12,16,20,23,24,32,40,48,64]
SIZES = [*range(1,13),15,16,20,23,24,31,32,48,64,96,128]
PARTS = ["tests",*(f"full-{n}-{j}" for n in CHUNKS for j in range(CHUNKS[n])),
         *(f"waves-{n}" for n in WAVES),*(f"law-{n}" for n in SIZES)]


def full(n,chunk):
    cells = c.window(n)
    # Test every possible faulty set in increasing size, without the sweep rule.
    costs = []
    for faulty in range(1<<n):
        exposed = sum(1<<j for j,(x,t) in enumerate(cells)
                      if ((1<<(2*t+1))-1)<<(x-t) & faulty)
        costs.append((faulty.bit_count(),exposed))
    costs.sort()
    width = (1<<len(cells))//CHUNKS[n]
    histogram = [0]*(n+1)
    flags = []
    outside = {(i,t) for i in range(n) for t in range(n) if t>min(i,n-1-i)}
    for mask in range(chunk*width,(chunk+1)*width):
        hits = {z for j,z in enumerate(cells) if mask>>j&1}
        best = next(f for f,x in costs if not mask & ~x)
        histogram[best] += 1
        sites = c.cover(n,hits)
        # Fill invalid samples in half the trials, including unilateral late data.
        if mask.bit_count()%2:
            hits |= outside
        if best!=len(sites) or c.read(n,hits)!=best or c.replay(n,hits,sites)!=hits:
            flags.append(mask)
            break
    return dict(n=n,histogram=histogram,flags=flags)


def wave(n):
    zero = (0,)*n
    one = (1,)*n
    tape = (zero,)*n
    common = tuple(tuple((i*t+t+1)%2 for i in range(n)) for t in range(n))
    flags = []
    def test(old,now,left,right,noise,reference=tape):
        a = c.local_wave(n,zero,zero,zero,zero,reference)
        b = c.local_wave(n,old,now,left,right,noise)
        hits = {(i,t) for t,(x,y) in enumerate(zip(a,b))
                for i,(l,r) in enumerate(zip(x,y)) if l!=r}
        return c.read(n,hits),len(hits)
    quiet = test(zero,zero,zero,zero,common,common)
    outside = test(zero,zero,one,one,tape)
    if quiet!=(0,0) or outside[0] or not outside[1]:
        flags.append("boundary")
    trials = 0
    for i in range(n):
        seed = tuple(int(i==j) for j in range(n))
        for old,now in ((seed,zero),(zero,seed),(seed,seed)):
            if test(old,now,one,one,tape)[0]>1:
                flags.append(i)
            trials += 1
        if test(zero,seed,zero,zero,tape)[0]!=1:
            flags.append(["early",i])
    # A disturbance introduced from an unreported port at tick zero is
    # observationally identical to a disagreement at the start of the tape.
    count = test(zero,zero,zero,zero,(one,)+tape[1:])[0]
    if count!=n or c.read(n,{(0,0)})!=1:
        flags.append("unaccounted input")
    return dict(n=n,individual=trials,external_hits=outside[1],external_score=outside[0],
                shared=quiet[0],local_count=count,flags=flags)


def law(n):
    row = c.blocks(n)
    h = len(c.window(n))
    flags = []
    if sum(row)!=1<<h or row[0]!=1:
        flags.append("mass")
    bins = {}
    for f in sorted({0,1,2,3,n//4,n//2,n-1}):
        if f>=n:
            continue
        from math import comb
        a,b = divmod(n-f,f+1)
        cost = (f+1-b)*((a+1)**2//4)+b*((a+2)**2//4)
        ways = sum(row[:f+1])
        if not (1<<(h-cost))<=ways<=comb(n,f)<<(h-cost):
            flags.append(f)
        bins[str(f)] = dict(miss_count=ways,cost=cost)
    return dict(n=n,exponent=h,bins=bins,histogram=row if n<=12 else None,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cone")
    what,*nums = part.split("-")
    return {"full":full,"waves":wave,"law":law}[what](*map(int,nums))


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Missing tests")
    flags = [p for p,x in rows.items() if x["flags"]]
    total = 0
    for n,chunks in CHUNKS.items():
        small = [rows[f"full-{n}-{j}"]["histogram"] for j in range(chunks)]
        histogram = list(map(sum,zip(*small)))
        if histogram!=rows[f"law-{n}"]["histogram"]:
            flags.append(n)
        total += sum(histogram)
    return dict(tests=rows["tests"]["tests"],enumerated=total,
                single_faults=sum(rows[f"waves-{n}"]["individual"] for n in WAVES),
                forecasts={str(n):rows[f"law-{n}"]["bins"] for n in (4,7,9,12,23)},
                flags=flags)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
