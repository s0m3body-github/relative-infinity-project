"""Probe remote-setting dependence before and after finite detector counting."""
from fractions import Fraction
import math
from ..batch import main
from .link import apply, turn, pair, weights, allocate

# Include rational, unequal and nonsymmetric pairs and a rank-one control.
SOURCES = {"balanced":pair(), "slight":pair(16,15), "tilted":pair(3,1),
           "skew":(5,-2,1,3), "product":(2,-1,6,-3)}
SIZES = (7,16,63,256,1024)


def worst(table):
    # Exact maximum of the two single-wing ranges with witness settings.
    best = Fraction(-1)
    for side,rows in (("A",table),("B",zip(*table))):
        for i,row in enumerate(rows):
            j = 1 if side=="A" else 2
            probs = [Fraction(w[0]+w[j],sum(w)) for w in row]
            low,high = min(probs),max(probs)
            if high-low > best:
                best = high-low
                arg = [side,i,probs.index(low),probs.index(high),str(low),str(high)]
    return dict(range=float(best),fraction=str(best),settings=arg)


def run(source,power,grid,steps):
    steps,grid,p = int(steps),int(grid),int(power)
    u = [turn(2*math.pi*i/steps,grid) for i in range(steps)]
    k = SOURCES[source]
    work = []
    for a in u:
        row = []
        for b in u:
            obj = apply(a,k,b)
            if obj != apply(a,k,b,True):
                raise ValueError("Order dependence in objective state")
            row.append(weights(obj,p))
        work.append(row)
    raw = worst(work)
    if (p==2 or source in ("balanced","product")) and raw["fraction"]!="0":
        raise ValueError("Expected an exact marginal invariant")
    tests = {}
    for m in SIZES:
        cases = {}
        for guard in (True,False):
            table = [[allocate(w,m,guard) for w in row] for row in work]
            observed = worst(table)
            if guard and raw["fraction"]=="0" and observed["fraction"]!="0":
                raise ValueError("Local counts changed with remote setting")
            err = max(abs(q/m-v/sum(w)) for t,r in zip(table,work)
                      for c,w in zip(t,r) for q,v in zip(c,w))
            if guard and err > 2/m+1e-14:
                raise ValueError("Count envelope")
            cases["guarded" if guard else "global"] = dict(**observed,max_cell_error=err)
        tests[str(m)] = cases
    return dict(raw=raw, tickets=tests, source=k, angle_step_turns=1/steps)


def reduce(rows):
    for key,v in rows.items():
        src,p,g,s = key
        if p=="2" and v["raw"]["fraction"]!="0":
            raise ValueError("Marginal changed")
    groups = {}
    for src in SOURCES:
        grouped = {}
        for p in (1,2,3,4):
            part = [r for (f,w,_,_),r in rows.items() if src==f and str(p)==w]
            raw = max((v["raw"] | dict(step=v["angle_step_turns"]) for v in part),
                      key=lambda x:x["range"])
            grouped[str(p)] = dict(raw=raw, counts={str(m):{
                key:max(r["tickets"][str(m)][key]["range"] for r in part)
                for key in ("global","guarded")} for m in SIZES})
        groups[src] = grouped
    return dict(groups=groups, grid={"/".join(k):v["raw"]["range"] for k,v in sorted(rows.items())},
                example=rows["tilted","2","32","64"])


if __name__=="__main__":
    main(run,reduce)
