"""Use a different material station's phase alone to predict signal observations."""
from collections import Counter
import json
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.signal import savgol_filter
from rip_queue.data import sha
from . import scheduled, reference_array as r, turn_reverse as rev

TIMES = (32,144,288,432,576)
SHIFTS = np.array([-.5,.5,-2.,2.,-4.5,-3.5,3.5,4.5,-4.,4.,0.])
CHANNELS = ("redshift","pulse","duration","drift","moving_redshift","moving_pulse",
            "moving_duration","moving_drift","analytic_drift")


def measures(a,b,start):
    z = lambda j:(b[j+1]-b[j])/(a[j+1]-a[j])-1
    return dict(redshift=float(z(0)),pulse=float(1+z(2)),duration=float(b[-1]-start),
                drift=float((z(6)-z(4))/(b[9]-b[8])))


def observed(a,b,t,sign,offset):
    sends = t+SHIFTS
    if not len(a["t"]) or not len(b["t"]) or sends.max()>a["t"][-1]:
        raise ArithmeticError("emitter")
    ee = np.interp(sends,a["t"],a["x"])
    roots = b["t"]-sign*b["x"]
    targets = sends-sign*ee+offset
    if min(targets)<roots[0] or max(targets)>roots[-1]:
        raise ArithmeticError("receiver")
    dates = np.interp(targets,roots,b["t"])
    if min(dates-sends)<=0.:
        raise ArithmeticError("image")
    initial = np.interp(sends,a["t"],a["tau"])
    received = np.interp(dates,b["t"],b["tau"])
    data = measures(initial,received,initial[-1])
    data["roots"] = dates.tolist()
    return data


def reference(phase,dt):
    # Recover the smooth rate from one prescribed, passive, different .60 instrument.
    w = 2*round(12/dt)+1
    data = savgol_filter(phase,w,5)
    fit = CubicSpline(np.arange(len(data))*dt,data)
    rate = fit(0,1)
    if rate<=0:
        raise ArithmeticError("donor rate")
    return CubicSpline(fit.x,(data-data[0])/rate)


def forecast(fit,t,d,obs):
    x = t+SHIFTS
    stat = x+d
    path = np.asarray(obs["roots"])
    if max(stat.max(),path.max())>fit.x[-1]:
        raise ArithmeticError("short donor")
    p = measures(fit(x),fit(stat),fit(t))
    m = measures(fit(x),fit(path),fit(t))
    p.update({"moving_"+k:y for k,y in m.items()})
    H = lambda s:fit(s,2)/fit(s,1)**2
    p["analytic_drift"] = float(fit(t+d,1)/fit(t,1)*H(t+d)-H(t))
    return p


def choose(far,j,k):
    return next((m for m in far if m!=j and m!=k),None)


def trial(key):
    case,size,letter,weight,grid = key.split("_")
    L = int(size)
    clocks,pair,status,info = r.trial(key,retain_paths=True)
    records,dates,donors = {},[],{}
    for j,c in enumerate(clocks):
        clear = r.distance(c["x"][:,None],pair[:len(c["x"])],L).min(axis=1)
        near = np.flatnonzero(clear<12.)
        far_until = ((near[0] if len(near) else len(clear))-1)/4
        dates.append(float(far_until))
        if letter=="A" and weight=="0" and far_until>=48:
            donors[str(j)] = c["tau"][:int(far_until*4)+1:4].tolist()
        for i,t in enumerate(TIMES):
            for d,sign in ((8,1),(8,-1),(1,1),(4,1)):
                k = (j+d)%8
                name = f"{j}_{d}_{sign}_{i}"
                try:
                    data = observed(c,clocks[k],t,sign,L*sign*((j+d)//8) if d!=8 else L)
                    if d!=8:
                        del data["duration"]
                        if max(data["roots"])>t+L+4.5:
                            raise ArithmeticError("image")
                    records[name] = data
                except ArithmeticError as exc:
                    records[name] = dict(lost=str(exc))
    return dict(**info,status=status,far_until=dates,donors=donors,observations=records)


def reduce(rows,flags):
    panels,errors,distribution = {},{},Counter()
    donors = {}
    for key,v in rows.items():
        if "lost" in v:
            continue
        if v["invalid"]:
            flags.append(key+" drift")
        distribution.update(v["status"])
        for j,tau in v.pop("donors").items():
            donors[key,j] = reference(np.asarray(tau),1.)
    prior = json.loads((scheduled.AREA/"reference_compare_results.json").read_bytes())["station_status"]
    for key,v in rows.items():
        if "lost" in v:
            continue
        name,L,a,w,n = key.split("_")
        L = int(L)
        source = f"{name}_{L}_A_0_{n}"
        by_kind = {}
        for tag,data in v.pop("observations").items():
            j,d,s,i = map(int,tag.split("_"))
            k,t = (j+d)%8,TIMES[i]
            group = "lap" if d==8 else "opposite" if d==4 else "neighbour"
            detail = by_kind.setdefault(group,dict(counts=Counter(),send={},stations=[0]*8,errors=[]))
            counts = detail["counts"]
            counts["attempts"] += 1
            if "lost" in data:
                counts["lost"] += 1
                continue
            counts["readable"] += 1
            until = max(data["roots"])
            if v["invalid"] or min(v["far_until"][j],v["far_until"][k])<until:
                counts["near_or_invalid"] += 1
                continue
            if rows.get(source,{}).get("invalid",True):
                counts["no_donor"] += 1
                continue
            far = [m for m,x in enumerate(rows[source]["far_until"])
                   if x>=max(until,t+L*d/8+4.5)+1 and (source,str(m)) in donors]
            m = choose(far,j,k)
            if m is None:
                counts["no_donor"] += 1
                continue
            p = forecast(donors[source,str(m)],t,L*d/8,data)
            resid = {label:float(p[label]-data[label.removeprefix("moving_").removeprefix("analytic_")])
                     for label in CHANNELS if label.removeprefix("moving_").removeprefix("analytic_") in data}
            counts["scored"] += 1
            detail["stations"][j] += 1
            detail["errors"].append(resid)
            if n=="32" and w=="0" and s==1:
                detail["send"][tag] = dict(donor=m,measured={k:x for k,x in data.items() if k!="roots"},
                                            predicted=p,residual=resid)
        for group,detail in by_kind.items():
            seq = detail.pop("errors")
            group_key = "_".join([name,str(L),w,n,group])
            errors.setdefault(group_key,[]).extend(seq)
            detail["rms"] = summarize(seq)
        panels[key] = by_kind
    return dict(panels=panels,station_status=dict(distribution),previous=prior,
                aggregates={k:summarize(seq) for k,seq in errors.items()})


def summarize(seq):
    if not seq:
        return dict(n=0)
    return dict(n=len(seq),**{k:float(np.sqrt(np.mean([x[k]**2 for x in seq]))) for k in seq[0]})


if __name__=="__main__":
    scheduled.study("clock-forecast","clock_forecast",{k:sha(scheduled.AREA/k) for k in (
        "reference_compare_results.json","reference_array.py","ring_escape.py","passage.py",
        "scale_release.py","second_scale.py","field_fall.py","carrier.py")},trial,reduce,protocol=rev.PROTOCOL)
