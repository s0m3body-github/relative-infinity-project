"""Preserve the thermal mode populations and combine simultaneous images before fitting."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.parallel_reductions import parents
from rip_queue.science import evidence, verdict
from .. import paired, reduce
from ... import study as s

ARCHIVE={"finehalf":"joint","finequarter":"small","finest":"axes",
         "lower":"depth","higher":"depth"}
ROOT=Path(__file__).parent


def combine(packs,weights):
    weights=np.asarray(weights,dtype=float)
    if (weights.shape!=(len(packs),) or not np.isfinite(weights).all() or
            min(weights)<0 or abs(sum(weights)-1.)>1.e-12):
        raise ValueError("Invalid spatial fractions")
    return dict(data={k:np.einsum("i,i...->...",weights,[p["data"][k] for p in packs])
                      for k in packs[0]["data"]},
                weight=float(weights@[p["weight"] for p in packs]),
                tail=max(p["tail"] for p in packs))


def spreads(levels):
    # Three shapes with the same 1% rms, plus wider and narrower stress tests.
    out={"nominal":{0:1.},"half":{-1:.125,0:.75,1:.125},"pair":{-1:.5,1:.5},
         "thin_tails":{-3:1/18,0:8/9,3:1/18},"broad":{-3:.25,0:.5,3:.25},
         "five":{-3:.1,-1:.2,0:.4,1:.2,3:.1}}
    if 2 in levels:
        out["medium_tails"]={-2:.125,0:.75,2:.125}
        out["seven"]={i:(4-abs(i))/16 for i in levels}
    return {k:v for k,v in out.items() if set(v)<=set(levels)}


def evaluate(d,by_level):
    forecasts={}
    for name,f in spreads(by_level).items():
        tests={}
        for prep in s.PREPS:
            row={}
            for law in ("local","wave"):
                packed=[by_level[j][law]["pixels"][prep] for j in f]
                image=combine(packed,list(f.values()))
                mixed=s.display(d,[{prep:image}],prep)
                def point(j):
                    return by_level[j][law]["cases"][prep]["score"]["predicted"]
                isolated=sum(w*point(j) for j,w in f.items())
                y=mixed["score"]["predicted"]
                if name=="nominal" and abs(y-point(0))>1.e-7:
                    raise ValueError("Nominal reconstruction")
                row[law]=dict(fit=mixed["score"],raw=mixed["raw_score"],width=mixed["width"],
                         width_ok=mixed["width_ok"],tail=mixed["tail"],edge=mixed["max_edge"],
                         side=mixed["side"][-1],offset=y-point(0),fit_minus_separate=y-isolated,
                         alternatives=mixed["alternatives"])
            row["gap"]=row["local"]["fit"]["predicted"]-row["wave"]["fit"]["predicted"]
            tests[prep]=row
        forecasts[name]=dict(weights=f,tests=tests)
    return forecasts


def archive(d,l):
    name="tube3-"+ARCHIVE[l]
    packets,hashes=parents(name)
    plan=json.loads((ROOT.parent/"jobs.json").read_text())["studies"]
    spec,=(r for r in plan if r["study"]==name)
    items={}
    twists=["-0.5","0.5"]
    for path in Path("/parents").glob("*.json"):
        r=json.loads(path.read_bytes())["run"]
        if r["revision"]!=spec["revision"]:
            raise ValueError("Mismatched archive")
    for p,files in packets:
        raw=files["propagation.json"]
        if ((p["level"],p["drive"],p["mode"])!=(l,d,"pair") or
            any(raw[k]!=x for k,x in p.items())):
            raise ValueError("Wrong baseline")
        items[p["twist"],p["block"]]=raw
    if set(items)!={(t,str(j)) for t in twists for j in range(s.KEEP//s.WIDTH)}:
        raise ValueError("Incomplete pixel archive")
    return dict(inputs=hashes,rows={l:{d:reduce.combine(d,l,"pair",twists,items,save_pixels=True)}})


if __name__=="__main__":
    mode,*args=sys.argv[1:]
    if mode=="score":
        paired.checks()
        report=reduce.score(*args,save_pixels=True)
    elif mode=="archive":
        report=archive(*args)
    elif mode=="pilot":
        level,=args
        r=paired.run("15",level,"pair","0.5","0",pilot=True)
        if set(r["parts"])!={"wave","local","zero"}:
            raise ValueError("Missing origin control")
        report=dict(level=level,init=r["init_s"],timing=r["timing"],
                    steps={k:v["steps"] for k,v in r["parts"].items()},phase=r["phase"])
    else:
        raise ValueError(mode)
    evidence("summary",report)
    verdict("diagnostic")
