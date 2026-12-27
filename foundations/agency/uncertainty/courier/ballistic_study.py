"""Exact measure at fixed added speed. Score every launch without sign postselection."""
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
from . import ballistic as b, access_study as parent
from synthesis.consolidation.world.relational.reflector.batch import run, tests

D = Path(__file__).parent
NAME = "agency-fifth"
FILES = [*parent.FILES,parent.__file__,*(D/y for y in ("access.json","ballistic-plan.md",
                          "ballistic-plan-push.json","ballistic.py","test_ballistic.py")),
         f"rip_queue/studies/{NAME}.json",
         *(f"rip_queue/recipes/{NAME}-{a}.json" for a in ("run","score"))]
SPEEDS = tuple(range(-20,21))
PARTS = ["tests",*(f"speed{v}" for v in SPEEDS)]
KEYS = ("early","first","home","both","strong","copy","triple")


def run_speed(v):
    flags = []
    tables = {}
    widths = list(b.cells(v))
    cells = []
    for left,right in widths:
        x = (left+right)/2
        order = b.route(v,x)
        if b.route(v,left) is not None or not order:
            flags.append(["cut",str(left)])
            continue
        direct = b.local(order)
        if direct!=b.local(b.grid(v,x)) or direct!=b.local(b.route(v,(left+2*right)/3)):
            flags.append(["route",str(x)])
        cells.append((left,right,order))
    if sum(u-l for l,u,_ in cells)!=1:
        flags.append("missing")
    for meter in b.AXES:
        flights = [(l,r,b.frames(order,meter)) for l,r,order in cells]
        for sign in ([1] if meter=="I" else [1,-1]):
            init = ("+" if sign==1 else "-")+meter
            probs = {k:F(0) for k in KEYS}
            witnesses = {}
            biases = defaultdict(F)
            for l,r,frames in flights:
                z = b.metrics(frames,sign)
                for k in KEYS:
                    if z[k]:
                        probs[k] += r-l
                        t = z["early"] if k in ("both","early","strong") else 12
                        marker = [t,str(l),str(r),z["read"][t-1],str((r+l)/2)]
                        earlier = witnesses.get(k)
                        if (not earlier or t<earlier[0] or
                            (t==earlier[0] and r-l>F(earlier[2])-F(earlier[1]))):
                            witnesses[k] = marker
                for t,label in enumerate(z["read"][:10],1):
                    if label:
                        biases[t,label[1]] += (1 if label[0]=="+" else -1)*(r-l)
                if z["copy"] and meter=="I":
                    flags.append(["unpolarized",str(l)])
            bias,lap,axis = max((abs(biases[t,a]),t,a) for t in range(1,11) for a in "XYZ")
            tables[init] = dict(mass={k:str(y) for k,y in probs.items()},witness=witnesses,
                                blind=[str((1+bias)/2),lap,axis,1 if biases[lap,axis]>=0 else -1])
    return dict(flags=flags,launches=len(cells),tables=tables)


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_ballistic")
    return run_speed(int(part[5:]))


def review(rows):
    flags = [k for k,y in rows.items() if y["flags"]]
    result = {}
    for kind in ("mixed","polarized"):
        data = [(v,n,y) for v in SPEEDS for n,y in rows[f"speed{v}"]["tables"].items()
                if (n=="+I")==(kind=="mixed")]
        out = {}
        for k in KEYS:
            mass,v,n = max((F(y["mass"][k]),v,n) for v,n,y in data)
            hits = [(y["witness"][k][0],abs(v),v,n,y["witness"][k])
                    for v,n,y in data if k in y["witness"]]
            out[k] = dict(best=[str(mass),v,n],solutions=len(hits),
                          first=min(hits) if hits else None)
        v,n,y = max(data,key=lambda d:F(d[2]["blind"][0]))
        out["blind"] = [v,n,y["blind"]]
        result[kind] = out
    return dict(flags=flags,tests=rows["tests"]["tests"],best=result,
                cells=sum(z.get("launches",0) for z in rows.values()))


if __name__=="__main__":
    run(NAME,PARTS,FILES,evaluate,review)
