"""Infer one detector on a single panel and predict every remaining readout."""
import json
import numpy as np
from ... import receiver
from .. import device
from . import link,angular,sideband,tasks

GROUPS = ("six","outcomes","unconditional","all")
PRIMARY = "0/diffusion/fidelity/redistribute/accepted"


def prepare(material,shape,anchor,memory,bar):
    if memory in ("kick","turn-both"):
        storage = json.loads((tasks.ROOT/"validation"/"storage.json").read_text())["models"][memory]
        s = np.array(storage["trajectory"])
        if abs(s.mean()-storage["survival"])>1.e-12:
            raise ValueError("altered storage")
    else:
        s = link.history(memory)
    rows = {}
    gates = receiver.gates()
    for w,tag in link.GATES.items():
        pair = []
        for k in link.LINKS:
            ratio = link.target(k,w,True)[2]/link.target(k,15.,True)[2]
            amp = .5*(np.sqrt(.9)+np.sqrt(link.visibilities(k,shape)[w]))
            rho = link.optical(k,w,True,ratio,amp**2)
            pair.append(link.phase(rho,sideband.gain(k,anchor)**float(material)))
        obs = device.readings() if w==15. else {}
        obs["pooled"] = gates[tag]
        obs["unconditional"] = gates[tag+" (unconditional)"]
        rows[w] = (device.source_corners(pair,"average",bar,s)[0],obs)
    return rows


def search(rows,n):
    labels = angular.labels(rows)
    fit = {k:np.array([i for i,name in enumerate(labels) if name.startswith("15/") and
                       (name.split("/")[1]==k or k=="all") and
                       (k!="unconditional" or not name.endswith("/avg"))]) for k in GROUPS}
    mix = device.mix(n)
    size = len(mix)
    result = {k:dict(fits=0,train=np.inf) for k in GROUPS}
    joint = 0
    for start in range(0,size*size,8192):
        i = np.arange(start,min(start+8192,size*size))
        a,b = mix[i//size],mix[i%size]
        weights = (a[:,:,None]*b[:,None,:]).reshape(-1,9)
        cal = abs(angular.residuals(*rows[15.],weights))
        for group,idx in fit.items():
            row = result[group]
            peak = np.max(cal[:,idx],axis=1)
            row["fits"] += int((peak<=2.).sum())
            ix = np.argmin(peak)
            if peak[ix]<row["train"]:
                row.update(train=peak[ix],directions=[a[ix].tolist(),b[ix].tolist()])
        ok = np.flatnonzero(cal.max(axis=1)<=2.)
        for w,(cells,obs) in rows.items():
            if w==15. or not len(ok):
                continue
            ok = ok[np.max(abs(angular.residuals(cells,obs,weights[ok])),axis=1)<=2.]
        joint += len(ok)
    for k,row in result.items():
        weights = np.outer(*row["directions"]).reshape(1,-1)
        y = angular.readout(rows,weights)[0]
        mask = np.ones(len(labels),bool)
        mask[fit[k]] = False
        held = abs(y[mask])
        row.update(reserved=held.max(),widths=dict(zip(labels,y,strict=True)),
                   failed=np.array(labels)[mask][held>2.].tolist())
    result.update(total=size*size,joint=joint)
    return result


def run(material,shape,anchor,memory,bar):
    settings = {"nominal":("accepted","measured"),"extremes":("low","high")}
    cases = {}
    for mode in settings[bar]:
        data = prepare(material,shape,anchor,memory,mode)
        cases[mode] = {str(n):search(data,n) for n in (12,24,48,72)}
    return cases


def reduce(rows):
    rows = {key.rsplit("/",1)[0]+"/"+mode:v for key,pair in rows.items() for mode,v in pair.items()}
    results = {}
    for key,v in rows.items():
        if key==PRIMARY:
            np.testing.assert_allclose(v["48"]["all"]["widths"]["10/unconditional/X"],
                                       -.709401963757989,rtol=0.,atol=1.e-10)
        out = {k:dict(joint=x["joint"],total=x["total"]) for k,x in v.items()}
        for name in GROUPS:
            if min(v[k]["joint"] for k in v)<0:
                raise ValueError("invalid joint count")
            for lo,hi in (("12","24"),("24","48"),("24","72")):
                if v[lo][name]["train"]+1.e-10<v[hi][name]["train"]:
                    raise ValueError("grid drift")
            for k,t in v.items():
                z = t[name]
                out[k][name] = {field:z[field] for field in ("train","reserved","fits","failed","directions")}
            out[name] = dict(both=all(max(v[k][name]["train"],v[k][name]["reserved"])<=2.
                                      for k in ("48","72")),
                             change=max(abs(value-v["72"][name]["widths"][label]) for label,value
                                        in v["48"][name]["widths"].items()))
        results[key] = out
    return dict(primary=rows[PRIMARY],cases=results)
