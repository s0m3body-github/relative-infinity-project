"""Use the issued field records and verify the interpolation by forward differences."""
from fractions import Fraction
import json
from synthesis.consolidation.world.relational.reflector.batch import run, tests
from . import cadence_study as calc
from .link_study import D

FILES=[*calc.FILES,*(D/f for f in ("cadence_study.py","cadence-original.json","correction.md",
                                    "correction-push.json","test_rescore.py")),
       "rip_queue/studies/present-rescore.json","rip_queue/recipes/present-rescore-run.json",
       "rip_queue/recipes/present-rescore-score.json"]
PARTS=["tests","score","linear","cubic","known"]


def newton(table,q,degree):
    left=q//64
    if degree==1:
        start=min(left,67)
    else:
        start=52 if left<=53 else 65 if left>=66 else left-1
    t=q-64*start
    result=[]
    for y in zip(*(table[i] for i in range(start,start+degree+1)),strict=True):
        v=Fraction(y[0])+Fraction(t*(y[1]-y[0]),64)
        if degree==3:
            v+=Fraction(t*(t-64)*(y[2]-2*y[1]+y[0]),2*64**2)
            v+=Fraction(t*(t-64)*(t-128)*(y[3]-3*y[2]+3*y[1]-y[0]),6*64**3)
        result.append(round(v))
    return result


def nearest(banks,obs,age,indices):
    def discrepancy(row):
        return max(abs(row[j]-obs[j]) for j in indices)
    scores=[min((discrepancy(row),q) for q,row in choices) for choices in banks]
    a,b=scores
    guess=None if a[0]==b[0] else int(b[0]<a[0])
    return [guess,scores[age^1][0]-scores[age][0],list(a),list(b)]


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_cadence",__package__+".test_rescore")
    frozen=json.loads((D/"cadence-original.json").read_text())
    rows=frozen["results"]
    if set(rows)!=set(calc.PARTS) or any(row["flags"] for p,row in rows.items() if p!="tests"):
        raise ValueError("damaged record")
    if part=="score":
        return calc.review(rows)
    d=1 if part=="linear" else 3
    def read(label,m):
        return [round(100000*v) for v in rows[label]["values"][m]]
    banks=[]
    values=0
    for m in (0,1):
        table={i:read(f"16_1_{i*4}_full",m) for i in range(52,69)}
        z=[]
        for q in range(52*64,68*64+1):
            x=newton(table,q,d)
            if x!=calc.interpolate(table,q,d):
                raise ValueError("interpolation disagreement")
            values+=len(x)
            z.append((q,x))
        banks.append(z)
    result={}
    for k in rows:
        if not k.startswith("32_"):
            continue
        q=int(k.split("_")[2])*16
        b=[[entry for entry in choices if entry[0]==q] for choices in banks] if part=="known" else banks
        result[k]={label:[nearest(b,read(k,m),m,idx) for m in (0,1)]
                   for label,idx in calc.MASKS.items()}
    return dict(values=values,decisions=result,flags=[])


def review(rows):
    flags=[]
    checked=0
    for mode in ("linear","cubic","known"):
        for k,r in rows[mode]["decisions"].items():
            for kind,v in r.items():
                if v!=rows["score"]["decisions"][k][mode+"_"+kind]:
                    flags.append([mode,k,kind])
                checked+=len(v)
    return dict(tests=rows["tests"]["tests"],decisions=checked,
                values=rows["linear"]["values"]+rows["cubic"]["values"],
                scores=rows["score"]["scores"],gain=rows["score"]["gain"],flags=flags)


if __name__=="__main__":
    run("present-rescore",PARTS,FILES,evaluate,review)
