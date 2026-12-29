"""Check the first gain, ties, wrong persistence and independent terminal recursions."""
from fractions import Fraction as F
from pathlib import Path
import json
from .batch import submit,tests
from .bit import optimal,full
from .edge import first,threshold,fixed,biased,witness,correlated

VALUES = tuple(F(x) for x in ("1/10","2/7","2/5","1/2","3/5","2/3","7/10","9/10"))
OFFSETS = (F(-1,10),F(0),F(1,10**18),F(1,10**9),F(1,10**5),
           F(1,1000),F(1,100),F(1,20),F(1,4),F(1,2),F(1))
PARTS = [str(n) for n in range(len(VALUES)*len(OFFSETS))]


def evaluate(k):
    if k=="tests":
        return tests("foundations.agency.through.keeper.test_edge")
    i,j = divmod(int(k),len(OFFSETS))
    v = VALUES[i]
    cut = threshold(v)
    c = cut+OFFSETS[j]*(1-cut)
    hit = first(v,c)
    flags = []
    n = 12
    vals = optimal(v,c,n)
    truth = full(v,c,n)
    if bool(hit)!=(c>cut):
        flags.append("threshold")
    for t,(r,s) in enumerate(zip(vals,truth),1):
        if not hit or t<hit[0]:
            if r[0]!=v or s!=v:
                flags.append("early")
        elif t==hit[0] and (r[0]!=v+hit[1] or s!=v+2*hit[1]):
            flags.append("half")
        if c==1 and r[0]!=fixed(v,t):
            flags.append("static")
    # Independent histories with calibrated marginal noise, changed temporal law.
    alt = [correlated(v,c,h,n) for h in (F(0),F(1,2),F(9,10),F(1))]
    if alt[0][0]!=truth[-1] or alt[-1][0]!=v or min(r[1] for r in alt)<-1e-10:
        flags.append("noise")
    tick = (1,2,3,7,10,15,16,31,64,127,256)[j]
    target = fixed(v,tick)
    if not target==biased(v,tick)[0]==witness(v,tick):
        flags.append("tilt")
    return dict(flags=flags,v=str(v),c=str(c),position=str(OFFSETS[j]),cut=str(cut),
                onset=None if not hit else [hit[0],float(hit[1]),float(hit[2])],
                bit=float(vals[-1][0]),histories=[[float(u),w] for u,w in alt],
                static=[tick,float(target)])


def review(rows):
    a = [rows[k] for k in PARTS]
    base = [x for x in a if x["v"]=="7/10"]
    checked = 0
    flags = []
    prior = json.loads(Path(__file__).with_name("keepbit.json").read_text())["results"]
    for row in prior.values():
        if row.get("c") in ("1","-1"):
            for w in row["rows"]:
                if F(w["best"])!=fixed(F(row["v"]),w["n"]):
                    flags.append("prior")
                checked += 1
    return dict(flags=flags,tests=rows["tests"]["tests"],cases=len(a),prior=checked,
                horizons=sum(bool(x["onset"] and x["onset"][0]<=12) for x in a),
                base=[[x["position"],x["onset"]] for x in base],
                at_boundary=base[1]["histories"],static=base[-1]["histories"])


if __name__=="__main__":
    submit("edge",PARTS,["edge.md","test_edge.py","edge.py","bit.py","keepbit.json"],
           evaluate,review)
