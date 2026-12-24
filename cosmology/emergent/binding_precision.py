"""Keep the unresolved original screen, then refine both routes by one level."""
import json
import sys
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import binding_limit as s

NAME = "recurring-cosmos-binding-precision-run"
RECIPE = s.d.u.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**s.SOURCES,"precision_grid":sha(RECIPE),
           **{k:sha(s.r.HERE/k) for k in ("binding_precision.py","binding_limit_results.json")}}
OLD = json.loads((s.r.HERE/"binding_limit_results.json").read_bytes())


def trial(key):
    L,level = key.split("_")
    length,load = int(L),float(level)
    tol,h,n = 1.e-11,.001,192
    def slope(fun):
        a,b = [(fun(t)-fun(-t))/(2*t) for t in (h,h/2)]
        return [a,b,(4*b-a)/3]
    def logratio(delta):
        x,y = s.frequencies(length,load,delta,tol)
        return float(s.np.log(y/x))
    background = slope(logratio)
    if load==0:
        return dict(background=background)
    calls = []
    def evaluate(a):
        row = s.terms(a,length,load,n,tol)
        calls.append(row)
        return row
    joint = evaluate(s.PAIR)
    def derivative(i):
        def at(delta):
            angles = list(s.PAIR)
            angles[i] += delta/4
            return evaluate(tuple(angles))["D"]/joint["w"][i]
        return slope(at)
    left,right = derivative(0),derivative(1)
    first,second = [evaluate((a,)) for a in s.PAIR]
    return dict(background=background,charge_route=[y-x for x,y in zip(left,right)],
        weight=first["D"]/first["E"]-second["D"]/second["E"],
        closure=max(abs(p["closure"]) for p in calls),charge=max(p["charge"] for p in calls),
        residual=max(p["residual"] for p in calls))


def summary():
    if OLD["flags"] or OLD["sources"]!=s.SOURCES:
        raise ValueError("unmatched first comparison")
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    flags = [k for k,x in data.items() if "lost" in x or x.get("closure",0.)>1.e-6 or x.get("charge",0.)>1.e-6]
    overview = {}
    for key,f in data.items():
        L,level = key.split("_")
        if level=="0" or key in flags or L+"_0" in flags:
            continue
        old = OLD["rows"][key+"_fine"]
        floor = max(abs(data[L+"_0"]["background"][-1]),abs(OLD["rows"][L+"_0_fine"]["background"][-1]))
        v = [x[k][-1] for x in (f,old) for k in ("background","charge_route")]
        overview.setdefault(L,{})[level] = dict(original=OLD["overview"][L][level]["clock"],
            clock=s.decision(v,floor),estimates=v,spread=max(v)-min(v),floor=floor,weight=f["weight"],
            weight_sign=s.decision([f["weight"],old["weight"]],0.),weight_change=abs(f["weight"]-old["weight"]))
    return dict(flags=flags,sources=SOURCES,inputs=inputs,rows=data,overview=overview)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        try:
            row = trial(key)
        except ArithmeticError as exc:
            row = dict(lost=str(exc))
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=row))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
