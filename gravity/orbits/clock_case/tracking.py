"""Rescore archived flight times against the reduced DSN data using exact timestamps."""
import csv
from collections import defaultdict
from datetime import datetime
from fractions import Fraction as F
from itertools import combinations
from math import prod, sqrt
from pathlib import Path

DATA = Path(__file__).with_name("data")
MODELS = ("linear_clock", "gr", "hajduch", "de430")


def contrast(t, y):
    """Signed divided difference normalized to unit sum of absolute weights."""
    w = [F(1,prod(x-z for j,z in enumerate(t) if i!=j)) for i,x in enumerate(t)]
    return sum(a*b for a,b in zip(w,y,strict=True))/sum(map(abs,w))


def metrics(errors):
    return dict(mean=float(sum(errors)/len(errors)),
                rms=sqrt(sum(e*e for e in errors)/len(errors)),
                peak=float(max(map(abs,errors))))


def dates(times, count):
    # Choose interior times nearest equal spacing in total absolute deviation.
    inner = min(combinations(range(1,len(times)-1),count-2),
                key=lambda ix:sum(abs((count-1)*times[j]-i*times[-1])
                                  for i,j in enumerate(ix,1)))
    return (0,*inner,len(times)-1)


def analyze():
    jpl = {}
    for line in (DATA/"messenger.txt").read_text().splitlines():
        p = line.split()
        if p and p[0]=="11":
            epoch = datetime.strptime(" ".join(p[3:7]),"%Y %b %d %H:%M:%S").isoformat()
            key = epoch,p[1],p[2]
            if key in jpl:
                raise ValueError("duplicate observation")
            jpl[key] = F(p[7])/10**6
    groups = defaultdict(list)
    rows = {"early":[], "later":[]}
    with (DATA/"ranges.csv").open(newline="") as stream:
        for record in csv.DictReader(stream):
            stamp,tx,rx = (record[k] for k in ("utc","transmit","receive"))
            y = jpl.pop((stamp,tx,rx))
            if abs(y-F(record["observed_roundtrip_s"])) > F(1,10**12):
                raise ValueError("time transcription mismatch")
            err = {k:(F(record[k+"_roundtrip_s"])-y)*F(299792458,2) for k in MODELS}
            if err["gr"]!=err["hajduch"]:
                raise ValueError("smooth limiting orbit no longer matches the reference")
            early = stamp<"2014-01-01"
            if record["split"]!=("fit" if early else "forecast"):
                raise ValueError("date split mismatch")
            rows["early" if early else "later"].append(err)
            if not early:
                groups[tx+"/"+rx].append((datetime.fromisoformat(stamp),err))
    if jpl or len(groups)!=13 or len(rows["early"])!=593 or len(rows["later"])!=220:
        raise ValueError("missing observations")
    result = {"counts":{k:len(v) for k,v in rows.items()}}
    for split,records in rows.items():
        result[split] = {k:metrics([r[k] for r in records]) for k in MODELS}
    stations = {}
    for name, visits in sorted(groups.items()):
        ts, errors = zip(*sorted(visits))
        t = [int((v-ts[0]).total_seconds()) for v in ts]
        rec = {"passes":len(ts)}
        for model in ("linear_clock","gr"):
            v = [r[model] for r in errors]
            rec[model] = metrics(v)
            for k, kind in [(3,"affine"),(4,"quadratic")]:
                if len(t)<k:
                    continue
                pick = dates(t,k)
                signed = contrast([t[j] for j in pick],[v[j] for j in pick])
                rec[kind+"_dates"] = [ts[j].isoformat() for j in pick]
                rec[model][kind+"_signed"] = float(signed)
                rec[model][kind+"_floor"] = float(abs(signed))
        stations[name] = rec
    result["stations"] = stations
    for kind in ("affine","quadratic"):
        subset = [r for r in stations.values() if kind+"_dates" in r]
        result[kind] = {"groups":len(subset)}
        for model in ("linear_clock","gr"):
            floors = [r[model][kind+"_floor"] for r in subset]
            result[kind][model] = dict(min_floor=min(floors),max_floor=max(floors))
    return result


if __name__=="__main__":
    import json
    print(json.dumps(analyze(),indent=2))
