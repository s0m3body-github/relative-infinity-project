"""Only the independent verifier enumerates candidate physical states."""
from itertools import product
from pathlib import Path
from . import recurrence as c
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-recurrence"
FILES = [*(D/x for x in ("__init__.py","protocol.md","plan-push.json","recurrence.py","test_recurrence.py")),
         f"rip_queue/studies/{NAME}.json",f"rip_queue/recipes/{NAME}-run.json",
         f"rip_queue/recipes/{NAME}-score.json"]
PARTS = ["tests","controls",*(f"law-{i}" for i in range(1,18)),
         *(f"all-{i}" for i in range(1,17)),*(f"states-{i}" for i in range(1,6)),
         *(f"pattern-{i}" for i in range(1,9))]
CAPS = (1,2,4,8,16,32,64,128,256,512,1024)


def complete(n):
    counts = [0]*n
    flags = []
    for word in product(range(2),repeat=n):
        for k in range(1,n+1):
            # A matching suffix in the first k positions, including overlaps.
            possible = any(word[i:i+n-k]==word[k:] for i in range(k))
            counts[k-1] += possible
            result = c.reproduce(word,k)
            if ((result is not None)!=possible or (possible and result!=word)
                    or possible!=c.compatible(word,k)):
                return dict(flags=[(word,k)])
    return dict(n=n,counts=counts,flags=flags)


def control():
    rows = []
    for k in CAPS:
        # The same readout can come from an external event, a single sensor
        # substitution or a deterministic clock with an additional state.
        record = (0,)*k+(1,)
        delayed = c.generate(0,(*range(1,k+1),0),record,k+1)
        raw = c.generate(0,(0,),(0,),k+1)
        faulty = raw[:k]+(1,)
        checks = [not c.compatible(record,k),c.compatible(record,k+1),
                  delayed==record==faulty,c.compatible(raw,1)]
        rows.append((k,all(checks)))
    return dict(rows=rows,flags=[k for k,ok in rows if not ok])


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_recurrence")
    if part=="controls":
        return control()
    name,arg = part.split("-")
    n = int(arg)
    if name=="all":
        return complete(n)
    if name=="states":
        samples = {}
        flags = []
        for rev in (False,True):
            length = n+6
            possible = c.machines(n,length,rev)
            samples[str(rev)] = len(possible)
            for x in product(range(2),repeat=length):
                if c.compatible(x,n,rev)!=(x in possible):
                    flags.append((rev,x))
                    break
        return dict(sizes=samples,flags=flags)
    if name=="pattern":
        return dict(values={str(k):c.automaton_count(k,n) for k in CAPS},flags=[])
    total = c.counts(CAPS[-1],n)
    flags = []
    for k,value in enumerate(total[1:],1):
        # Union upper bound and second moment on starts outside the template.
        m = max(0,k-n+1)
        if not (0<=value<=min(1<<(k+n),k<<k) and
                value*((1<<n)+m-1)>=m<<(k+n)):
            flags.append(k)
    return dict(values={str(k):total[k] for k in sorted(set(CAPS)|set(range(1,17)))},
                flags=flags)


def review(rows):
    if set(rows)!=set(PARTS):
        raise ValueError("Incomplete recurrence study")
    flags = [p for p,v in rows.items() if v["flags"]]
    for n in range(1,17):
        for k,value in enumerate(rows[f"all-{n}"].get("counts",[]),1):
            if k<n and rows[f"law-{n-k}"]["values"][str(k)]!=value:
                flags.append([k,n])
    for m in range(1,9):
        for k,value in rows[f"pattern-{m}"]["values"].items():
            if rows[f"law-{m}"]["values"][k]!=value:
                flags.append([k,m])
    evidence = {}
    for k in CAPS:
        prev = 1<<k
        for m in range(1,18):
            den = 1<<(k+m)
            possible = rows[f"law-{m}"]["values"][str(k)]
            if possible>2*prev:
                flags.append(["monotonicity",k,m])
            if 100*possible<=den:
                evidence[str(k)] = dict(extra=m,length=k+m,possible=possible,total=den,
                                        before_ppm=2000000*prev//den,after_ppm=1000000*possible//den)
                break
            prev = possible
        else:
            flags.append(["waiting",k])
    return dict(tests=rows["tests"]["tests"],first99=evidence,
                complete=sum(1<<n for n in range(1,17)),flags=flags)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
