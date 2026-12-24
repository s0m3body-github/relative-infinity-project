"""Cross the response histories, exposure times and measured expansion inputs."""
import sys
from rip_queue.science import evidence,verdict
from rip_queue.data import sha
from . import memory as m

b,r = m.b,m.b.r
NAME = "world-expansion-memory-run"
RECIPE = r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=r.read(RECIPE)["parameters"]["part"]["choices"])
SOURCES = {**b.SOURCES,"grid":sha(RECIPE),**{k:sha(r.HERE/k) for k in (
    "balance_results.json","memory_checks.json","memory.py","memory.md","test_memory.py","verify.py","survey.py")}}
CHECKS = r.read(r.HERE/"memory_checks.json")
COLUMNS = ["strain","rate","clock","dissipation","work","budget","Q","power_TW","heat","escaped"]


def trial(key):
    source,model,age,start = key.split("_")
    T,h = m.AGES[int(age)],r.H[source]
    errors,rows = [],[]
    for tau in m.TIMES:
        z1,z = [m.simulate(h,m.MODELS[model],T,tau,start=="warm",n) for n in (24,48)]
        err,clock = m.refine(z1,z,h)
        errors.append([err,clock])
        measure = m.evaluate(z)
        if not measure["clock"]["common"]["inside"]:
            raise ArithmeticError("common clock")
        compact = [z[k] for k in ("x","rate","optical","d","w","spent","Q")]
        compact.extend([measure["TW"],z["retained"],z["escaped"]])
        rows.append(dict(values=compact,checks=measure))
    return dict(rows=rows,maximum=list(map(max,zip(*errors))),errors=errors)


def bad(x):
    return not (x[0]<1.e-9 and x[1]<1.e-23)


def score():
    data,ids = r.collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    return summarize(data,ids)


def summarize(data,ids):
    if not CHECKS["ok"] or not r.read(r.HERE/"balance_results.json")["ok"]:
        raise ArithmeticError("controls")
    flags,missed,extrema = [],[],[]
    rows,examples,limits = {},{},{}
    total,forecasts = 0,0
    for key in GRID["part"]:
        packet = data[key,]["row"]
        source,model,age,start = key.split("_")
        extrema.append(packet["maximum"])
        if bad(packet["maximum"]):
            flags.append([key,packet["maximum"]])
        history,views = [],[]
        for tau,w in zip(m.TIMES,packet["rows"],strict=True):
            total += 1
            v,c = w["values"],w["checks"]
            history.append(v)
            d = c["strong"]
            if tau in (m.TIMES[0],1.):
                forecasts += 1
                if (v[7][0] <= b.MAX_HEAT)!=(tau<1):
                    missed.append([key,tau,v[7][0]])
            decisions = dict(slow=c["clock"]["slow"]["inside"],fast=c["clock"]["fast"]["inside"],
                            era=c["era"]["inside"],radius=c["radius"]["inside"],budget=d["budget"],
                            prompt=v[7][0]<=b.MAX_HEAT,delayed=v[7][-2]<=b.MAX_HEAT,
                            solar=d["D"]<=b.CAP,weak_heat=1.e-8*v[7][0]<=b.MAX_HEAT)
            for name in ("weak","strong"):
                for j,label in enumerate(("prompt","10k","1M","100M","4G","retained")):
                    ok = (c[name]["fractions"][j] is not None and c[name]["budget"] and
                          decisions["radius"] and decisions["slow"])
                    decisions[name+"_"+label] = ok
            if model=="flat" and age=="2" and source in ("local0","microwave0") and start=="cold":
                views.append(dict(tau=tau,checks=c))
            for tag in ("all",source,model,start,"age"+age):
                a = limits.setdefault(tag,dict(total=0))
                a["total"] += 1
                for name,ok in decisions.items():
                    a[name] = a.get(name,0)+int(ok)
        if views:
            examples[key] = views
        rows[key] = history
    if len(examples)!=2 or len(ids)!=108 or total!=108*len(m.TIMES) or forecasts!=216:
        flags.append("incomplete")
    return dict(flags=flags,missed=missed,forecasts=forecasts,maximum=list(map(max,zip(*extrema))),
                sources=SOURCES,inputs=ids,checks=CHECKS,ages=m.AGES,times=m.TIMES,
                residence=[0.,*m.DELAYS,"retained"],columns=COLUMNS,counts=limits,examples=examples,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = trial(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = bad(z["maximum"])
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
