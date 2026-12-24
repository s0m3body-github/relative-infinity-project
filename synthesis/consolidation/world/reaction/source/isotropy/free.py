"""Matched free releases, held field and impulse at common time zero."""
import json
import sys
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect
from . import drives as d, modes as m

t,HERE = m.t,d.HERE
NAME = "world-isotropy-free-run"
RECIPE = HERE.parents[5]/f"rip_queue/recipes/{NAME}.json"
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
FILES = ("free.py","../rotation/protocol.md","../rotation/results.json")
SOURCES = {**d.SOURCES,**{k:sha(HERE/k) for k in FILES},"free":sha(RECIPE)}
LAUNCH = ("first","second","positive","negative","tilted_rest","forward","reverse")


def describe(v,target):
    first,second = map(float,target)
    pos,rest = v["positive"],v["tilted_rest"]
    J = t.cross(v["q"][:-1],v["velocity"])[:,4]/t.OMEGA
    peak = float(J[np.argmax(abs(J))])
    first_rate,second_rate = [v[k]["rates"][-1][0] for k in LAUNCH[:2]]
    biggest = max(v[k]["change"] for k in LAUNCH[2:])
    values = [*pos["rates"][-1],(first+second)/2,pos["change"],pos["final"],rest["change"],
              rest["induced"],v["forward"]["change"],v["reverse"]["change"],pos["without_cross"],
              first_rate,second_rate,first,second,biggest,peak]
    for i,tag in enumerate(LAUNCH):
        z = v[tag]
        rate,angular = z["rates"][-1]
        ref = (first,second)[i] if i<2 else (first+second)/2
        values += [rate,angular,None if rate is None else rate-ref,z["change"],z["final"]]
    return values


def run(key):
    model,n,w,shape,pl = key.split("-")
    n,w = int(n),int(w)
    lam,b = m.bank(model,n,w,shape,1,(pl,))
    weak = t.reference(w,shape,48)
    errors = dict(weak=float(max(abs(t.reference(w,shape,32)-weak))))
    rows,stability = {},{}
    normals = list(m.local.NORMALS) if (w and n in (64,128)) or (not w and pl!="old") else ["axis"]
    for normal in normals:
        if normal in t.FRACTIONS:
            pair = t.pair((lam,b["first"],b[pl]),normal)
            h = np.array(t.FRACTIONS[normal])
        else:
            pair = m.plane(lam,b,pl,normal)
            h = m.local.tensors(normal)[1]
        factor = h*weak[0]+(1-h)*weak[1]
        steps = ["clock","half"]
        if (w and n<=192) or (not w and pl=="old"):
            steps.append("quarter")
        if not w and pl!="old":
            steps = ["clock"]
        if model!="old":
            steps.append("native")
        for step in steps:
            a = m.clock(model,step)
            k = t.kernel(pair,1/(n*a),t.r.cycle_weights(n,a).shape[1])
            for i,mass in enumerate(t.r.MASSES):
                name = f"{n}-{w}-{shape}-{pl}-{normal}-{step}-{i}"
                z = t.response(pair,n,a,mass,prepared=k,paths=True)
                stability[name] = [z["status"],z["field"],*z["inertia"],*z.get("margin",[])]
                if z["status"]!="ok":
                    continue
                values = describe(z,t.OMEGA**4/(5*mass)*factor)
                rows[name] = values
                e = z["error"]
                if normal=="body":
                    e["body"] = values[14]
                e["launch"] = max(abs(z["positive"]["injection"][1]-1),
                                  abs(z["negative"]["injection"][1]+1))
                e["signed"] = abs(abs(values[15])-values[6])
                for label,x in e.items():
                    errors[label] = max(errors.get(label,0.),x)
    return dict(rows=rows,stability=stability,errors=errors)


def score():
    data,ids = collect(NAME,GRID,lambda z:z["sources"]==SOURCES)
    old = json.loads((HERE/FILES[-1]).read_bytes())
    flags = [] if d.TESTS["ok"] and not old["flags"] and not m.FIXED["flags"] else ["controls"]
    rows,maximum,stability,excluded = {},{},{},{}
    original,changed,missing = 0,[],[]
    for key in GRID["part"]:
        model = key.split("-")[0]
        z = data[key,]["row"]
        for label,x in z["errors"].items():
            maximum[label] = max(maximum.get(label,0.),x)
            if not np.isfinite(x) or x>(1.e-11 if label=="weak" else 1.e-10):
                flags.append([key,label,x])
        for item,record in z["stability"].items():
            name = model+"-"+item
            if name in stability:
                raise ValueError(name)
            stability[name] = record
            status = record[0]
            if model=="old" and (item in old["rows"] or item in old["excluded"]):
                original += 1
                if status!=old["excluded"].get(item,"ok"):
                    changed.append(name)
                elif status=="ok":
                    for x,y in zip(z["rows"][item][:15],old["rows"][item],strict=True):
                        if x is None or y is None:
                            if x!=y:
                                changed.append(name)
                        else:
                            maximum["original"] = max(maximum.get("original",0.),abs(x-y))
                            if abs(x-y)>1.e-10:
                                changed.append(name)
            if status!="ok":
                excluded[name] = status
                if item.split("-")[1]!="0":
                    flags.append([name,status])
                continue
            row = z["rows"][item]
            if item.split("-")[1]!="0" and None in row[:2]:
                flags.append([name,"cycle sign"])
            rows[name] = row
    for name in old["excluded"]:
        if "old-"+name not in stability:
            missing.append(name)
    if missing or changed or not original:
        flags.append("original controls")
    columns = old["columns"]+["signed_rest"]+[k+"_"+s for k in LAUNCH for s in
              ("E","J","E_minus_weak","peak","final")]
    cut = {k:v[:16] for k,v in rows.items() if "-512-" in k and "-eight-axis-" in k}
    return dict(sources=SOURCES,inputs=ids,tests=d.TESTS,flags=flags,maximum=maximum,
                original=original,changed=changed,missing=missing,columns=columns,
                stability_columns=["status","field","inertia1","inertia2","margin1","margin2"],
                stability=stability,excluded=excluded,cut=cut,rows=rows)


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        z = run(key)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=z))
        fail = max(z["errors"].values())>1.e-10 or z["errors"]["weak"]>1.e-11
    else:
        z = score()
        evidence("summary",z)
        fail = bool(z["flags"])
    verdict("gap" if fail else "diagnostic")
