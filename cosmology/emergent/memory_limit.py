"""Convergence and waveform dependence of the remaining matched time difference."""
import json
from functools import lru_cache
import numpy as np
from rip_queue.data import sha
from . import scheduled, pair_memory as p

CHECK = scheduled.AREA/"memory_check_results.json"
OLD = scheduled.AREA/"pair_memory_results.json"
ANGLES = dict(A=.60,B=.85,C=p.m.MATCH)


@lru_cache(None)
def prior():
    return json.loads(CHECK.read_bytes())


def norms(shape):
    f = p.drive(shape,128)[:-1]
    z = np.fft.fft(f)/len(f)
    k = np.fft.fftfreq(len(f))*len(f)*2*np.pi
    return [float(np.sum(abs(z*k**j)**2)) for j in (1,2)]


def trial(key):
    shape,T,case,angle = key.split("_")
    T = int(T)
    factor = 2 if case=="time" else 1
    n = 20 if case in ("time","strong") else int(case)
    eps = 1. if case=="strong" else .5
    F = p.drive(shape,2*n*factor*T)
    v,check = p.evolve(ANGLES[angle],F,T,384,n,factor,eps,0.,512)
    return dict(phase=v.tolist(),charge=check.tolist())


def read(x):
    return dict(cut=float(x[0]),end=float(x[-1]),mean=float(np.mean(.5*(x[256:-1]+x[257:]))),
                span=float(np.ptp(x[256:])))


def reduce(rows,flags):
    old = json.loads(OLD.read_bytes())
    if prior()["flags"]:
        flags.append("original check")
    for k,item in rows.items():
        if "lost" not in item and max(item["charge"])>1.e-3:
            flags.append(k+" charge")
    out = {}
    for shape in p.SHAPES:
        j1,j2 = norms(shape)
        for tag,letter in (("base","B"),("matched","C")):
            table = out[shape+"_"+tag] = {}
            for T in (1024,2048,4096):
                cases = {}
                for case in ("16","20","24","strong","time"):
                    if case=="16" and T<4096:
                        cases[case] = old["rows"][f"{shape}_{T}_fine"][tag]
                        continue
                    a,b = [rows.get(f"{shape}_{T}_{case}_{i}",{}) for i in ("A",letter)]
                    if "phase" in a and "phase" in b:
                        cases[case] = read(np.asarray(a["phase"])-b["phase"])
                if not all(key in cases for key in ("16","20","24")):
                    flags.append(f"{shape} {T} incomplete")
                    continue
                leading = (p.m.K(ANGLES[letter])-p.m.K(.60))*j1*1.e-6/T
                item = table[str(T)] = dict(leading=leading,J=j1,J2=j2,span=cases["24"]["span"])
                for key in ("cut","mean","end"):
                    z = {name:v[key] for name,v in cases.items()}
                    q = z["24"]
                    data = item[key] = dict(phase=q,mesh=abs(q-z["20"]),coarse=abs(z["20"]-z["16"]),
                        coefficient=(q-leading)*T**3*1.e6/j2)
                    for name in ("strong","time"):
                        if name in z:
                            data[name] = abs(z[name]-z["20"])
                    if T>1024 and q and str(T//2) in table:
                        data["suppression"] = table[str(T//2)][key]["phase"]/q
    return dict(series=out)


if __name__=="__main__":
    scheduled.study("memory-limit","memory_limit",{**p.m.f.SOURCES,"first":sha(OLD),"checked":sha(CHECK),
        **{k:sha(scheduled.AREA/k) for k in ("pair_memory.py","pulse_variation.py","extended_forecast.md")}},
        trial,reduce)
