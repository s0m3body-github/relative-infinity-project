"""Audit the archived detector values using independent instantaneous launch rates."""
import sys
import json
import unittest
from functools import lru_cache
from . import clock_paths as q, carrier as c
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence,verdict
from synthesis.consolidation.shear.summarize import collect

HERE = q.p.r.HERE
NAME = "recurring-cosmos-path-review-run"
RECIPE = q.p.r.ROOT/"rip_queue/recipes"/(NAME+".json")
GRID = dict(part=json.loads(RECIPE.read_bytes())["parameters"]["part"]["choices"])
SOURCES = {**q.SOURCES,"audit_grid":sha(RECIPE),
           **{k:sha(HERE/k) for k in ("path_review.md","path_review.py","test_path_review.py","path_results.json")}}


@lru_cache(maxsize=1)
def archive():
    a = json.loads((HERE/"path_results.json").read_bytes())
    if a["flags"] or a["sources"]!=q.SOURCES:
        raise ValueError("unmatched path study")
    return a


def elapsed(phase,rate):
    return float(phase[0]/rate[0]-phase[1]/rate[1])


def launch_rates(L,level,v,n):
    angles = (.6,.6) if level=="equal" else q.p.BASE
    parts = [q.inert.moving(a,q.LEVELS[level],L,n,k*v,True)
             for k,a in zip((1,-1),angles)]
    x = parts[0][0]
    z = np.stack([r[1] for r in parts])
    mid = len(x)//2
    other = np.array([parts[j][2][mid] for j in (1,0)])
    expected = np.array([r[4] for r in parts])+other
    s = c.State(n,c.OMEGA**2*q.LEVELS[level],0.,x,z,parts[0][2]+parts[1][2],parts[0][3]+parts[1][3])
    s.unit = np.exp(2j*np.pi*x/L)
    R,T = abs(z[:,0])**2,abs(z[:,1])**2
    speed = (np.sum((R-T)*s.unit,axis=1)/np.sum((R+T)*s.unit,axis=1)).real
    u,w = z[:,0,mid],z[:,1,mid]
    a,b = c.motion.derivative(z,1/n)[:,:,mid].T
    spatial = (1+s.phi[mid]+((a-b)/(u+w)).imag-((T[:,mid]*u+R[:,mid]*w)/(u+w)).real
               -speed*((a+b)/(u+w)).imag)
    samples = [q.read(s)[1]]
    for _ in range(2):
        c.advance(s,n//4)
        samples.append(q.read(s)[1])
    phase = q.phase_trace(samples)
    measured = (4*phase[:,1]-phase[:,2])/.5
    return expected,spatial,other,measured


def path(tag,n):
    L,level,speed,direction = tag.split("_")
    active = archive()["rows"]["path_"+tag+"_"+str(n)]
    v = float(speed)*(1 if direction=="right" else -1)
    expected,spatial,other,measured = launch_rates(int(L),level,v,n)
    phase = active["phase"]
    raw = active["normalized"]
    analytic = elapsed(phase,expected)
    direct = elapsed(phase,spatial)
    kin = (1+abs(v))/(1-abs(v))
    circle = int(L)/(2*abs(v))
    packets = active["arrival"]
    track = np.array(active["track"])
    valid = track[:,0]<=active["time"]
    times = track[valid,0]
    traced = track[valid,3]/expected[0]-track[valid,4]/expected[1]
    return dict(raw=raw,coarser=active["coarser"],isolated=active["isolated"],
                t=active["time"],lateness=active["time"]-circle,visibility=active["visibility"],
                analytic=analytic,direct=direct,error=raw-analytic,rate_initial=expected.tolist(),
                rate_fields=spatial.tolist(),rate_instability=float(max(abs(measured-expected))),
                other=other.tolist(),replay=float(max(abs(measured-active["rate"]))),
                pde=float(max(abs(expected-spatial))),charge=active["charge"],energy=active["energy"],
                kinematic=kin,packets=[r["factor"] for r in packets],cycles=[r["cycles"] for r in packets],
                phase_range=[float(min(traced)),float(max(traced))],
                history=[[float(f),float(np.interp(f*active["time"],times,traced))] for f in (.25,.5,.75)])


def pulse(tag,n):
    L,level,duration,amplitude = tag.split("_")
    T = int(duration)
    plus,minus,zero = [archive()["rows"][f"pulse_{L}_{level}_{duration}_{a}_{n}"]
                       for a in (amplitude,"-"+amplitude,"0")]
    def odd(k):
        return .5*(np.asarray(plus[k])-np.asarray(minus[k]))
    def even(k):
        return .5*(np.asarray(plus[k])+np.asarray(minus[k]))-np.asarray(zero[k])
    curve = odd("signal")
    late = curve[T:]
    def max_abs(x):
        return float(np.max(abs(x)))
    def series(v,k):
        return np.array([t[k] for t in v["track"]])
    widths0 = series(zero,"width")
    widths = .5*(series(plus,"width")-series(minus,"width"))/widths0
    overlap = series(zero,"overlap")-.5*(series(plus,"overlap")+series(minus,"overlap"))
    flips = np.flatnonzero(late[:-1]*late[1:]<0)
    crossings = flips-late[flips]/(late[flips+1]-late[flips])
    return dict(peak=max_abs(curve[:T+1]),after=max_abs(late),last=max_abs(late[-32:]),
        end=float(odd("phase")),cut=float(odd("cut")),late_rate=float(odd("recovery")),
        mean_late_rate=float((odd("phase")-odd("cut"))/128),zero_phase=zero["phase"],
        phase_even=float(even("phase")),plus_minus_zero=plus["phase"]-zero["phase"],
        post_range=[float(min(late)),float(max(late))],crossings=crossings.tolist(),
        omega=float(np.pi/np.mean(np.diff(crossings))) if len(crossings)>2 else None,
        width_peak=max_abs(widths),width_late=max_abs(widths[-9:]),
        overlap_end=overlap[-1].tolist(),energy=float(even("energy")),net=even("net").tolist(),
        outward=even("outward").tolist(),charge=max(r["charge"] for r in (plus,minus,zero)),
        curve=curve.tolist())


def compare(x,k):
    lo,mid,hi = [v[k] for v in x]
    d = abs(hi-mid)
    return dict(fine=hi,change=d,coarse_change=abs(mid-lo),resolved=abs(hi)>4*max(d,1.e-12),
                extrapolation=(4*hi-mid)/3,prior=(4*mid-lo)/3)


def difference(rows,refs,fields):
    pairs = [{k:x[k]-y[k] for k in fields} for x,y in zip(rows,refs)]
    return {k:compare(pairs,k) for k in fields}


def summary():
    jobs,inputs = collect(NAME,GRID,lambda x:x["sources"]==SOURCES)
    data = {k:jobs[k,]["row"] for k in GRID["part"]}
    reunion,recovery,flags = {},{},[]
    names = ("analytic","raw","isolated","direct","lateness")
    def group(tag):
        return [data[f"{tag}_{n}"] for n in c.MESH]
    for key,v in data.items():
        tag,n = key.rsplit("_",1)
        if v["replay"]>1.e-10 or v["charge"]>1.e-7 or (n=="96" and v["pde"]>1.e-9):
            flags.append(key)
        if n!="96":
            continue
        L,level,speed,orientation = tag.split("_")
        x = group(tag)
        out = {k:compare(x,k) for k in names}
        if level!="equal":
            reverse = group(tag.rsplit("_",1)[0]+("_left" if orientation=="right" else "_right"))
            out["reverse"] = max(abs(a["analytic"]-b["analytic"]) for a,b in zip(x,reverse))
        if level in ("inferred","forecast","old"):
            control = group(tag.replace(level,"passive"))
            out["excess"] = difference(x,control,names)
            if len(v["packets"])==len(control[-1]["packets"]):
                out["interval_excess"] = (np.asarray(v["packets"])-control[-1]["packets"]).tolist()
        reunion[tag] = out
    pulses = {k:[pulse(k,n) for n in c.MESH] for k in archive()["recovery"]}
    for key,x in pulses.items():
        L,level,T,b = key.split("_")
        fields = ("peak","last","cut","end","after","energy","phase_even","width_peak","width_late")
        out = {k:compare(x,k) for k in fields}
        control = key.replace(level,"passive")
        if level!="passive" and control in pulses:
            out["feedback"] = difference(x,pulses[control],fields)
            a,b0 = [np.asarray(rows[-1]["curve"]) for rows in (x,pulses[control])]
            out["relative_rms"] = float(np.linalg.norm(a-b0)/np.linalg.norm(a))
        if b=="0.001" and key[:-1]+"05" in pulses:
            half = pulses[key[:-1]+"05"][-1]
            out["half"] = {k:2*half[k]/x[-1][k]-1 for k in ("peak","last","cut","end") if x[-1][k]}
        if level=="inferred" and L=="384" and T=="128" and b=="0.001":
            out["slower"] = {u:{k:x[-1][k]/pulses[key.replace("_128_","_"+u+"_")][-1][k]
                                 for k in ("peak","last","after","end")} for u in ("256","512")}
        recovery[key] = out
    for packets in pulses.values():
        for packet in packets:
            packet.pop("curve")
    tests = unittest.TextTestRunner(verbosity=2).run(
        unittest.defaultTestLoader.loadTestsFromName(__package__+".test_path_review"))
    if not tests.wasSuccessful():
        flags.append("tests")
    return dict(flags=flags,tests=tests.testsRun,sources=SOURCES,inputs=inputs,rows=data,
        reunion=reunion,recovery=recovery,pulses=pulses,max_charge=max(v["charge"] for v in archive()["rows"].values()),
        min_visibility=min(v["visibility"] for v in data.values()),max_replay=max(v["replay"] for v in data.values()),
        max_pde=max(v["pde"] for k,v in data.items() if k.endswith("_96")),
        max_reverse=max(v.get("reverse",0.) for v in reunion.values()),
        max_equal=max(abs(v["analytic"]) for k,v in data.items() if "_equal_" in k))


if __name__=="__main__":
    if len(sys.argv)>1:
        key = sys.argv[1]
        tag,n = key.rsplit("_",1)
        evidence("reading",dict(parameters=dict(part=key),sources=SOURCES,row=path(tag,int(n))))
        verdict("diagnostic")
    else:
        results = summary()
        evidence("summary",results)
        verdict("gap" if results["flags"] else "diagnostic")
