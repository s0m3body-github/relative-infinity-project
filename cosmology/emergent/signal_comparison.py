"""Calibrate moving clocks using only records of emitted and received cycles."""
import json
from . import scheduled,clock_paths as q,carrier as c
from rip_queue.data import sha
import numpy as np

ARCHIVE = scheduled.AREA/"path_results.json"
GATES = (1/32,1/8,1/2,1)


def compare(t,x,cycles,L):
    gap = x[0]-x[1]
    arrival = float(np.interp(L,gap,t))
    if gap[-1]<L or min(np.diff(gap))<=0:
        raise ArithmeticError("missing or ambiguous meeting")
    def at(a,time):
        return float(np.interp(time,t,a))
    phases = np.array([at(z,arrival) for z in cycles])
    def packet(i,k0,k1,side,offset):
        j = 1-i
        direction = side if i==0 else -side
        arclength = offset if i==0 else -offset
        w = cycles[i]
        if w[0]>k0 or w[-1]<k1:
            raise ArithmeticError("missing emitted label")
        emitted = np.interp([k0,k1],w,t)
        # t - direction*x is constant on the characteristic.
        retarded = emitted-direction*np.interp(emitted,t,x[i])
        target = t-direction*(x[j]+arclength)
        if min(np.diff(target))<=0:
            raise ArithmeticError("noncausal trajectory")
        if retarded[0]<target[0] or retarded[1]>target[-1]:
            return None
        received = np.interp(retarded,target,t)
        if np.min(received-emitted)<-1.e-7:
            raise ArithmeticError("acausal packet")
        count = np.interp(received,t,cycles[j])
        return dict(received=received.tolist(),transmitted=emitted.tolist(),count=float(count[1]-count[0]))
    def gate(d,after):
        pair = []
        for i in (0,1):
            if after:
                p = packet(i,phases[i],phases[i]+d,-1,L)
            else:
                p = packet(i,-d,0.,1,0.)
            if p is None:
                raise ArithmeticError("signal missed calibration")
            pair.append(p)
        return dict(ratio=float(np.sqrt(pair[0]["count"]/pair[1]["count"])),AB=pair[0],BA=pair[1])
    gates = {}
    for d in GATES:
        a,b = gate(d,False),gate(d,True)
        gates[str(d)] = dict(before=a,after=b,drift=b["ratio"]/a["ratio"]-1.,
            cycles=float(phases[0]-phases[1]/a["ratio"]))
    exchange = {}
    for count in (1,2,4,8):
        record = {}
        for i,name in enumerate(("AB","BA")):
            p = packet(i,count,count+1,-1,0.)
            record[name] = p["count"] if p and p["received"][-1]<arrival else None
        exchange[str(count)] = record
    return dict(arrival=arrival,phases=phases.tolist(),gates=gates,exchange=exchange)


def previous_meeting(rows,key):
    # The historical equal-clock control was measured rightward only.
    if "path_"+key not in rows and "_equal_" in key and "_left_" in key:
        return None
    return rows["path_"+key]["time"]


def trial(key):
    L,level,speed,direction,n = key.split("_")
    L,n = int(L),int(n)
    v = float(speed)*(1 if direction=="right" else -1)
    angles = (.6,.6) if level=="equal" else q.p.BASE
    previous = previous_meeting(json.loads(ARCHIVE.read_bytes())["rows"],key)
    sample_centre = L/(2*abs(v)) if previous is None else previous
    def side(sign):
        s,_ = q.release(angles,v,L,q.LEVELS[level],n)
        total = (32 if sign<0 else int(L/(2*abs(v)))+36)*n
        at = 0
        out = []
        while at<=total:
            pos,z,vis = q.read(s)
            out.append((at*sign/n,pos,z,vis))
            if at==total:
                break
            step = 1 if at<3*n or abs(at/n-sample_centre)<3 else n//8
            step = min(total-at,step)
            c.advance(s,step*sign)
            at += step
        return out
    prior,flight = side(-1),side(1)
    records = prior[:0:-1]+flight
    t = np.array([x[0] for x in records])
    pos = np.sign(v)*L/(2*np.pi)*np.unwrap(2*np.pi*np.array([r[1] for r in records]).T/L,axis=1)
    phase = q.phase_trace([x[2] for x in records])/(2*np.pi)
    mid = len(prior)-1
    phase -= phase[:,mid,None].copy()
    pos -= pos[:,mid,None].copy()
    row = compare(t,pos,phase,L)
    take = slice(mid%2,None,2)
    coarse = compare(t[take],pos[:,take],phase[:,take],L)
    row["temporal"] = {k:abs(x["cycles"]-coarse["gates"][k]["cycles"]) for k,x in row["gates"].items()}
    row["minimum"] = min(x[3] for x in records)
    row["previous"] = None if previous is None else abs(row["arrival"]-previous)
    return row


def reduce(rows,flags):
    out = {}
    for key,v in rows.items():
        L,level,speed,direction,n = key.split("_")
        if "lost" in v:
            continue
        if v["minimum"]<.5:
            flags.append(key+" localization")
        if n!="96" or direction!="right":
            continue
        other = [rows[key.replace(x,y)] for x,y in (("_96","_48"),("right","left"),(level,"passive"))]
        if any("lost" in r for r in other):
            continue
        mid,rev,passive = other
        group = {}
        for k,r in v["gates"].items():
            group[k] = dict(cycles=r["cycles"],mesh=abs(r["cycles"]-mid["gates"][k]["cycles"]),
                temporal=v["temporal"][k],reverse=abs(r["cycles"]-rev["gates"][k]["cycles"]),
                excess=r["cycles"]-passive["gates"][k]["cycles"] if level=="inferred" else None,
                rate=r["drift"],rate_change=abs(r["drift"]-mid["gates"][k]["drift"]))
        out[f"{L}_{level}_{speed}"] = group
    controls = {key:max(abs(x["cycles"]) for x in v["gates"].values())
                for key,v in rows.items() if "_equal_" in key and "lost" not in v}
    return dict(comparisons=out,equal_checks=controls)


if __name__=="__main__":
    scheduled.study("signals","signal_comparison",{**q.SOURCES,"archive":sha(ARCHIVE)},trial,reduce)
