"""Independent enumeration of complete histories and a spectral calculation."""
from itertools import combinations
from pathlib import Path
from . import alignment as a
from .cycle_study import types
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-alignment"
FILES = [*(D/y for y in ("__init__.py","protocol.md","cycle.py","cycle_study.py",
                          "beyond-plan.md","beyond-plan-push.json","alignment.py","test_alignment.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
PARTS = ["tests",*(f"binary-{i}" for i in range(16)),*(f"multiple-{i}" for i in range(24))]


def matrix(i):
    if i==0:
        return ((1,1,1),(4,4,4),(1,1,1))
    if i==1:
        return ((1,0,0),(0,4,0),(0,0,16))
    if i==2:
        return ((4,1,16),(1,4,1))
    values = (0,1,4,16,64)
    return tuple(tuple(values[(i*x+y*y+(i//5)*y+x*y+2*x*x+i)%5]
                       for y in range(3)) for x in range(2+i%2))


def trial(tables,four):
    flags = []
    cases = records = edges = ties = independent = 0
    worst = 0.
    for table in tables:
        any_minor = any(table[i][k]*table[j][l]!=table[i][l]*table[j][k]
                        for i,j in combinations(range(len(table)),2)
                        for k,l in combinations(range(len(table[0])),2))
        independent += int(not any_minor)
        for m in range(2,7):
            risks = {}
            for parts in types(m,m):
                exact,tie = a.overlap(table,parts)
                risks[parts] = exact
                cases += 1
                ties += int(tie>0)
                records += (len(table)*len(table[0]))**m
                if four:
                    worst = max(worst,abs(float(exact)-a.integral(table,parts)))
                if not any_minor and 2*exact!=1:
                    flags.append(["independent",table,parts])
            for parts,old in risks.items():
                for i,j in combinations(range(len(parts)),2):
                    merged = [k for h,k in enumerate(parts) if h not in (i,j)]
                    merged.append(parts[i]+parts[j])
                    new = risks[tuple(sorted(merged,reverse=True))]
                    edges += 1
                    if new>old or any_minor!=(new<old):
                        flags.append(["merge",table,parts,i,j])
    if worst>2e-12:
        flags.append("Fourier")
    return dict(flags=flags,tables=len(tables),independent=independent,cases=cases,
                edges=edges,ties=ties,records=records,worst=worst)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_alignment")
    kind,i = part.split("-")
    i = int(i)
    if kind=="multiple":
        return dict(trial([matrix(i)],True),table=matrix(i))
    tables = [((k//64,k//16%4),(k//4%4,k%4)) for k in range(i*16,i*16+16) if k]
    return trial(tables,False)


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    data = [v for k,v in rows.items() if k!="tests"]
    counts = {k:sum(r[k] for r in data) for k in
              ("tables","independent","cases","edges","ties","records")}
    if counts["tables"]!=279 or counts["ties"]!=counts["cases"]:
        flags.append("enumeration")
    return dict(flags=flags,tests=rows["tests"]["tests"],worst=max(r["worst"] for r in data),**counts)


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
