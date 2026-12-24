"""Prespecified work comparisons with identical periodic boxes and held drives."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import modes as m, witness as w

HERE = w.HERE
NAME = "world-isotropy-drives-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("modes.py","test_modes.py","checks.json","check.py","witness_results.json","comparison.md",
         "drives.py","../rotation/turn.py","../rotation/local.py","../combined.py","../release.py",
         "../rotation/flux/isolated/drive/placement_results.json")
SOURCES = {**w.SOURCES,**{"old_"+k:v for k,v in m.placement.SOURCES.items()},
           **{k:sha(HERE/k) for k in FILES},"drives":sha(RECIPE)}
TESTS = json.loads((HERE/"checks.json").read_bytes())


def run(key):
    model,n,width,shape,L = key.split("-")
    n,width,L = map(int,(n,width,L))
    lam,b = m.bank(model,n,width,shape,L)
    steps = ["clock","half"]
    if n<=256:
        steps.append("quarter")
    if model!="old":
        steps.append("native")
    rows,errors = {},{}
    for step in steps:
        a = m.clock(model,step)
        for pl,cases in m.work(lam,b,n,a).items():
            rows[f"{step}-{pl}"] = cases
            for tag,line in cases.items():
                errors["body"] = max(errors.get("body",0.),abs(line[3]))
        if model=="old" and step=="clock":
            for tag,pair in m.drive.spectrum(n,step,width,shape,"four",n*L).items():
                direct = m.drive.line(pair,1/(n*a))
                x = np.array(rows["clock-four"][tag])-direct
                errors["old"] = max(errors.get("old",0.),float(max(abs(x))))
    return dict(rows=rows,errors=errors)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/FILES[-1]).read_bytes())
    flags = [] if TESTS["ok"] and not old["flags"] and not m.FIXED["flags"] else ["controls"]
    rows,maximum,domain,cut,volume = {},{},{},{},{}
    for key in GRID["part"]:
        model,n,width,shape,L = key.split("-")
        z = data[key,]["row"]
        for label,x in z["errors"].items():
            maximum[label] = max(maximum.get(label,0.),x)
            if not np.isfinite(x) or x>1.e-10:
                flags.append([key,label,x])
        for item,cases in z["rows"].items():
            step,pl = item.split("-")
            suffix = f"{n}-{step}-{width}-{shape}-{pl}"
            rows[f"{model}-{L}-{suffix}"] = cases
            if model=="old" and L=="1" and suffix in old["rows"]:
                domain[suffix] = {tag:(np.array(row)-old["rows"][suffix][tag]).tolist()
                                  for tag,row in cases.items()}
    for key,cases in rows.items():
        if key.split("-")[1]=="2":
            unit = rows[key.replace("-2-","-1-",1)]
            volume[key] = {tag:(np.array(row)-unit[tag]).tolist() for tag,row in cases.items()}
    missed = []
    for step in ("clock","half"):
        for width in (16,32):
            suffix = f"512-{step}-{width}-sphere-eight"
            for tag in ("8","16"):
                name = suffix+"-"+tag
                a,b,c = [rows[f"{model}-1-{suffix}"][tag] for model in ("old","full","mean")]
                u = rows[f"full-1-512-native-{width}-sphere-eight"][tag]
                cut[name] = dict(old=a[-1],full=b[-1],mean=c[-1],native=u[-1],
                                 work_shift=[b[i]-a[i] for i in (0,1)])
                if abs(b[-1])>=abs(a[-1]):
                    missed.append(name)
    if not domain or not volume or len(cut)!=8:
        flags.append("missing controls")
    return dict(sources=SOURCES,inputs=ids,tests=TESTS,flags=flags,maximum=maximum,
                columns=m.drive.COLUMNS,missed=missed,cut=cut,unit_minus_isolated=domain,
                double_minus_unit=volume,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>1.e-10
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"] or z["missed"])
    verdict("gap" if fail else "diagnostic")
