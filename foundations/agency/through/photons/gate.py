"""Read the archive's two spike formats and compare fixed observation windows."""
from math import exp, fsum, pi, sqrt
from collections import defaultdict
import numpy as np
from .trials import ITEMS,read
from .choice import limits
from .overlap import bounds,at

FILES = sorted(s for s in ITEMS if s.startswith("RGC Data/"))


def aperture():
    """Unweighted 560 um stimulus and the authors' effective receptive field."""
    mm = (sqrt(4.2**2+4*.038*29.9)-4.2)/.076
    sigma = 1.05*(51.8+20.6*mm)/2000
    full = 110000*pi*.28**2
    rings = 110000*pi*(.005*sigma)**2*fsum(
        (2*k+1)*(exp(-(.005*k)**2/2)+exp(-(.005*(k+1))**2/2))/2 for k in range(1000))
    continuous = 110000*2*pi*sigma**2*(1-exp(-12.5))
    return full,rings,abs(rings/continuous-1)


def presence(times):
    return (any(-350<=t< -50 for t in times),any(50<=t<350 for t in times))


def report(a,b,direction):
    # Compare independent binary records. Stored fair bit for ties.
    same = a*b+(1-a)*(1-b)
    return same/2 + (a*(1-b) if direction>0 else (1-a)*b)


def records(path,root):
    data = read(path,root,["out","ResponseParams"])
    if "ResponseParams" in data:
        raw = data["ResponseParams"]
        group = [raw] if isinstance(raw,dict) else list(raw)
        levels = [float(z["flashStrength"]) for z in group]
        # Released extraction code uses per-flash R*/rod at the low scale.
        factor = 1.4 if min(levels)<.01 else 1.4/4000
        chunks = [z["spikeTimes"] for z in group]
        before = 500.
        kind = "new"
    else:
        raw = data["out"]
        levels = np.atleast_1d(raw["splitValue"]).tolist()
        factor = 1.4*float(raw["stimTime"])/1000
        chunks = raw["spt"] if len(levels)>1 else [raw["spt"]]
        before = float(raw["preTime"])
        kind = "old"
        if before<350 or float(raw["tailTime"])+float(raw["stimTime"])<350:
            raise ValueError("window coverage")
    dropped = short = 0
    summary = []
    for value,block in zip(levels,chunks,strict=True):
        events = [np.asarray(c,dtype=float).ravel() for c in np.atleast_1d(block)]
        if any(not np.isfinite(e).all() for e in events):
            raise ValueError("nonfinite spikes")
        if kind=="new":
            limit = sum(map(len,events))/len(events)+40
            kept = [v/10-before for v in events if len(v)<=limit]
            dropped += len(events)-len(kept)
            events = kept
        if len(events)<20 or value<0:
            short += 1
            continue
        if value!=float(value) or factor<=0:
            raise ValueError("invalid level")
        left,right = zip(*(presence(v) for v in events))
        summary.append((float(value)*factor,len(events),sum(left),sum(right)))
    return dict(flags=[],kind=kind,direction=1 if "/ON/" in path else -1,levels=sorted(summary),
                removed=dropped,skipped=short)


def test_pair(low,high,direction,family):
    outputs = []
    for i in (2,3):
        a,b = high[i]/high[1],low[i]/low[1]
        answer = report(a,b,direction)
        delta = (high[i]*low[1]-low[i]*high[1])/(low[1]*high[1])
        if (abs(report(b,a,direction)+answer-1)>1e-14 or abs(2*answer-1-delta*direction)>1e-14
                or abs(report(a,a,direction)-.5)>1e-14):
            raise ArithmeticError("gate")
        outputs.append(dict(delta=delta,accuracy=answer,lower=limits(delta,low[1],high[1],family)))
    return outputs


def summarize(rows):
    full,weighted,error = aperture()
    family = 2*sum(max(len(z["levels"])-1,0) for z in rows)
    cuts = {}
    groups = defaultdict(list)
    for z in rows:
        mode = "ON" if z["direction"]==1 else "OFF"
        for high in z["levels"][1:]:
            low = z["levels"][0]
            levels = high[0],low[0]
            if levels not in cuts:
                cuts[levels] = [bounds(h*levels[0],h*levels[1])[0] for h in (full,weighted)]
            for label,data in zip(("pre","post"),test_pair(low,high,z["direction"],family)):
                h = data["lower"]
                data["floor"] = [at(c,h) if h<=c[-1][0] else None for c in cuts[levels]]
                data["violations"] = [abs(data["delta"])>c[-1][0] for c in cuts[levels]]
                groups[mode+"_"+label].append(data)
    result = {}
    for key,v in groups.items():
        result[key] = dict(pairs=len(v),more_spikes=sum(x["delta"]>0 for x in v),
                           fewer_spikes=sum(x["delta"]<0 for x in v),
                           positive=sum(x["lower"]>0 and x["accuracy"]>.5 for x in v),
                           reversed=sum(x["lower"]>0 and x["accuracy"]<.5 for x in v),
                           point_outside=[sum(x["violations"][i] for x in v) for i in (0,1)],
                           lower_outside=[sum(x["floor"][i] is None for x in v) for i in (0,1)],
                           peak=[max(x["floor"][i] or 0 for x in v) for i in (0,1)])
    return dict(files=len(rows),full=full,effective=weighted,relative=error,family=family,
                epochs=sum(q[1] for z in rows for q in z["levels"]),
                dropped=sum(z["removed"] for z in rows),skipped=sum(z["skipped"] for z in rows),
                usable=sum(len(z["levels"])>=2 for z in rows),groups=result)
