"""Check the readout without using the bench or fitted tables as an oracle."""
from pathlib import Path
from . import address as a, patch as p
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-patch"
FILES = [*(D/x for x in ("__init__.py","protocol.md","patch-plan.md","construction-plan.md",
                         "patch-plan-push.json","address.py","patch.py",
                         "test_address.py","test_patch.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
CHUNKS = {**{i:1 for i in range(1,7)},7:4,8:32}
WIDTHS = (9,15,16,17,31,32,63,64,127,128,255,256,257,511,512,513,1024)
PARTS = ["tests","boundary","faults",*(f"full-{n}-{j}" for n in CHUNKS for j in range(CHUNKS[n])),
         *(f"laws-{n}-{j}" for n in range(1,17) for j in range(1<<max(n-12,0))),
         *(f"fit-{n}" for n in WIDTHS)]
MODES = ("fixed","shared","site")


def full(n,chunk):
    width = (1<<p.cells(n))//CHUNKS[n]
    yes = worlds = individual = 0
    for word in range(chunk*width,(chunk+1)*width):
        rows = p.unpack(n,word)
        count = p.alternatives(n,rows)
        observed = p.read(rows,n)
        loose = p.read(rows,n,shared=False)
        if observed!=bool(count) or (observed and not loose):
            return dict(flags=[["reader",word]])
        if n>2:
            noisy = [row|((1<<t)-1)|(((1<<t)-1)<<(n-t)) for t,row in enumerate(rows)]
            if p.read(noisy,n)!=observed:
                return dict(flags=[["outside",word]])
        for mode in MODES:
            if not a.demonstrate(n,rows,mode)["agrees"]:
                return dict(flags=[[mode,word]])
        yes += observed
        individual += loose
        worlds += count
    return dict(n=n,yes=yes,worlds=worlds,site=individual,total=width,flags=[])


def fit(n):
    rows = [sum(((i*i+t+7*i*t)%13<5)<<i for i in range(n)) for t in range((n+1)//2)]
    out = {}
    flags = []
    for mode in MODES:
        reading = a.demonstrate(n,rows,mode)
        b = 1
        tables = {"fixed":0,"shared":1,"site":n}[mode]
        while b*(n+tables*(1<<(3*b))) < p.cells(n):
            b += 1
        out[mode] = dict(lower=b,**reading)
        if b>reading["bits"] or not reading["agrees"]:
            flags.append(mode)
    return dict(bounds=out,flags=flags)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_patch",__package__+".test_address")
    if part=="boundary":
        flags = []
        for rule in range(256):
            for seed in (0,0x6cc9,0xffff):
                for noise in (0,1):
                    if not p.read(p.boundary(16,rule,seed,noise),16):
                        flags.append([rule,seed,noise])
        return dict(flags=flags)
    if part=="faults":
        # Hidden stationary second bit at one site released by right shift.
        rows = list(a.emit([0,2,0,0],None,2))
        faulty = [0,0]
        faulty[1] ^= 2
        varying = [0,sum(v<<i for i,v in enumerate((0,1,0,0)))]
        ok = rows==faulty==varying and not p.read(rows,4) and p.read(rows,4,False)
        return dict(flags=[] if ok else ["omitted bit"],record=rows)
    kind,*parts = part.split("-")
    n = int(parts[0])
    if kind=="fit":
        return fit(n)
    j = int(parts[1])
    if kind=="full":
        return full(n,j)
    size = 1<<min(12,n)
    return dict(n=n,usage=p.usage(n,j*size,(j+1)*size),flags=[])


def review(rows):
    flags = [k for k,v in rows.items() if v["flags"]]
    result = {}
    for n in range(1,17):
        parts = [v for k,v in rows.items() if k.startswith(f"laws-{n}-")]
        counts = list(map(sum,zip(*(v["usage"] for v in parts))))
        total = sum(x<<j for j,x in enumerate(counts))
        count,rem = divmod(total,256)
        if rem or sum(counts)!=1<<(n+8) or count>1<<min(p.cells(n),n+8):
            flags.append(["ceiling",n])
        row = dict(possible=count,histogram=counts,all=1<<p.cells(n))
        if n in CHUNKS:
            parts = [v for k,v in rows.items() if k.startswith(f"full-{n}-")]
            if (sum(v.get("yes",0) for v in parts)!=count or
                    sum(v.get("worlds",0) for v in parts)!=1<<(n+8)):
                flags.append(["cross",n])
            row["site"] = sum(v.get("site",0) for v in parts)
        result[str(n)] = row
    return dict(flags=flags,counts=result,tests=rows["tests"]["tests"],
                histories=sum(v.get("total",0) for v in rows.values()),
                large={str(k):rows[f"fit-{k}"]["bounds"] for k in (16,64,256,1024)})


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
