"""Replay both phase decisions and retain endpoint results alongside the strict criterion."""
from . import return_span as r, scheduled
import numpy as np
from rip_queue.data import sha
import json


def net(data,j):
    i = int(np.ceil(max(v["crossings"][0] for v in data)/16))
    steps = [np.diff(v["long"][:j+1]) for v in data]
    total = [v["long"][j]/v["long"][0]-1 for v in data]
    after = [v["long"][j]/v["long"][i]-1 for v in data]
    return dict(start=16*i,total=total,after=after,positive=min(total+after)>0.,
        falls=[int(sum(s<0)) for s in steps],smallest=[float(min(s)) for s in steps],
        largest=[float(max(s)) for s in steps],
        spread=np.ptp([v["crossings"][:3] for v in data],axis=0).tolist())


def reduce(rows,flags):
    old = json.loads((scheduled.AREA/"return_span_results.json").read_bytes())
    summary = r.reduce(rows,flags)
    changes,screen = [],{}
    distance = 0.
    for k,v in rows.items():
        if "lost" in v:
            continue
        for field in ("marks","charge"):
            a,b = v[field],old["rows"][k][field]
            if any(a[f]!=b[f] for f in ("reason","last","crossings","half_last","half_crossings")):
                changes.append(k+" "+field)
            for name in ("local","long"):
                n = min(len(a[name]),len(b[name]))
                if n:
                    distance = max(distance,float(max(abs(np.subtract(a[name][:n],b[name][:n])))))
    for key,v in summary["series"].items():
        tag,field = key.rsplit("_",1)
        for t,w in v["windows"].items():
            if min(w["count"])<3:
                continue
            data = [rows[tag+"_"+str(n)][field] for n in (8,16,32)]
            z = w["net"] = net(data,int(t)//16)
            z["retained"] = min(min(rows[tag+"_"+str(n)]["retained"][:int(t)//16+1]) for n in (8,16,32))
            if z["positive"]:
                screen.setdefault(key,[]).append(int(t))
    return dict(**summary,changes=changes,distance=distance,net=screen)


if __name__=="__main__":
    scheduled.study("span-guard","span_guard",{k:sha(scheduled.AREA/k) for k in (
        "binding_order.py","passage.py","signal_order.py","field_fall.py","test_return_span.py",
        "scale_release.py","second_scale.py","background_binding.py","carrier.py",
        "return_span_results.json","return_span.py")},r.trial,reduce)
