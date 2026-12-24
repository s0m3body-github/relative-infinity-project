"""One real field history per job, with a common comparison on the computed traces."""
import json
from pathlib import Path
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from .. import check
from . import release as model

HERE = Path(__file__).resolve().parent
RECIPE = HERE.parents[6]/"rip_queue/recipes/world-flux-run.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("protocol.md","current.py","release.py","test_flux.py","study.py","operator_check.py",
         "operator.json","../local_results.json","../results.json","../boundary_results.json")
SOURCES = {**{f"../{k}":v for k,v in check.SOURCES.items()},**{k:sha(HERE/k) for k in FILES},
           "recipe":sha(RECIPE)}
COLUMNS = ["material_E","material_J","interaction_E","interaction_J","source","static",
           "component_transfer","torque"]
CUT = ["inside_E","inside_J","inside_component","out_E","out_J","out_component"]


def run(key):
    n,w,shape,place,normal,step,m,launch,rule = key.split("-")
    return model.run(int(n),int(w),shape,place,normal,step,int(m),launch,rule)


def score():
    data,ids = collect("world-flux-run",GRID,lambda x: x["sources"]==SOURCES)
    old = json.loads((HERE.parent/"local_results.json").read_bytes())["rows"]
    tests = json.loads((HERE/"operator.json").read_bytes())
    flags = [] if tests["ok"] else ["tests"]
    maximum,rows,sensitivity = {},{},{}
    direct = reversed_pairs = 0
    def verify(label,x):
        maximum[label] = max(maximum.get(label,0.),float(x))
        if not np.isfinite(x) or x>1.e-10:
            flags.append([key,label,float(x)])
    def trace(name):
        return np.asarray(data[name,]["row"]["trace"])
    for key in GRID["part"]:
        row = data[key,]["row"]
        n,w,shape,place,normal,step,m,launch,rule = key.split("-")
        tr = trace(key)
        for label,x in row["error"].items():
            verify(label,x)
        if m=="0" and launch in ("tilted_rest","forward","reverse"):
            ref = "-".join((n,w,shape,place,normal,step,"still" if launch=="tilted_rest" else launch))
            if ref in old:
                direct += 1
                verify("direct_signed",abs(row["signed_peak"]-old[ref]["signed_peak"]))
                verify("direct_final",abs(row["last"]-old[ref]["last"]))
        if launch=="positive" and normal=="axis" and place!="old":
            other = trace(key.replace("positive","negative"))
            reversed_pairs += 1
            sign = np.array([1,-1,1,-1,-1,-1,-1,-1]+[1,-1,-1,1,-1,-1]*len(row["radii"]))
            verify("reflection",model.peak(other-tr*sign))
        if place!=rule and place!="old":
            primary = trace(key.rsplit("-",1)[0]+"-"+place)
            delta = tr-primary
            verify("same_motion",model.peak(delta[:,:4]))
            sensitivity[key] = dict(torque=model.peak(delta[:,7]),out_J=model.peak(delta[:,12]),
                                    final=float(delta[-1,12]))
        summary = {k:v for k,v in row.items() if k not in ("trace","error")}
        summary["end"] = dict(zip(COLUMNS,tr[-1,:8].tolist()))
        cuts = {}
        for i,r in enumerate(row["radii"]):
            s = tr[:,8+6*i:14+6*i]
            cuts[str(r)] = dict(zip(CUT,s[-1].tolist()))
            cuts[str(r)].update(out_orbital=float(s[-1,4]-s[-1,5]),peak_E=model.peak(s[:,3]),
                                peak_J=model.peak(s[:,4]))
        summary["cuts"] = cuts
        rows[key] = summary
    return dict(sources=SOURCES,inputs=ids,tests=tests,flags=flags,maximum=maximum,
                columns=COLUMNS,cut_columns=CUT,direct=direct,reflections=reversed_pairs,
                sensitivity=sensitivity,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        verdict("gap" if max(z["error"].values())>1.e-10 else "diagnostic")
    else:
        z = score()
        evidence("summary",z)
        verdict("gap" if z["flags"] else "diagnostic")
