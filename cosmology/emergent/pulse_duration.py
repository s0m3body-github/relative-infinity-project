"""Duration diagnostics use both signs and the corresponding unforced clock."""
from . import closed_pulse as old,carrier as c,moment_response as m,scheduled
from . import clock_paths as q
from rip_queue.data import sha
import numpy as np
from functools import lru_cache
import json

DURATIONS = (32,64,96,128,192,256,384,512,768,1024,1536)
TIMES = (0,128,256,512)
J = {"wave":13*np.pi**2/4,"hump":np.pi**2/2}
F2 = {"wave":3/16,"hump":3/8}
OLD = scheduled.AREA/"closed_pulse_results.json"


@lru_cache(maxsize=1)
def archive():
    return json.loads(OLD.read_bytes())["rows"]


def static(level,h):
    g = m.p.Grid(384,144)
    a = m.p.BASE
    load = q.LEVELS[level]
    w = g.solve(a,load).w
    def F(t):
        rate = g.solve(a,load,offset=t).w/w
        return float(rate[0]-rate[1])
    return .5*(F(h)+F(-h))/h**2


def trial(key):
    level,shape,T,sign,n = key.split("_")
    T,n = int(T),int(n)
    s,w,_ = q.d.prepare(q.p.BASE,0.,q.LEVELS[level],384,n,tol=1.e-10)
    q0,E0 = c.charge(s),sum(c.energy(s)[:2])
    z0 = s.z.copy()
    mid = len(s.x)//2
    taps = np.empty((4*(T+512)+1,2),complex)
    run = q.step if shape=="wave" else old.hump
    B = old.AMPLITUDE[sign]
    checks = {}
    for i in range(len(taps)):
        if i and i<=4*T:
            run(s.z,s.phi,s.pi,n,s.kappa,(i-1)*(n//4),n//4,T,B)
        elif i:
            c.advance(s,n//4)
        taps[i] = s.z[:,:,mid].sum(axis=1)
        if i%4==0 and i//4-T in TIMES:
            checks[str(i//4-T)] = dict(energy=sum(c.energy(s)[:2])-E0,
                overlap=(abs(np.sum(z0.conj()*s.z,axis=(1,2)))/(n*q0)).tolist())
    phi = q.phase_trace(taps)
    diff = phi[0]/w[0]-phi[1]/w[1]
    return dict(record=diff[4*T::4].tolist(),charge=float(max(abs(c.charge(s)-q0))),
                minimum=float(abs(taps).min()),checks=checks)


def experiment(rows,T,shape,level,n):
    def get(sign):
        if sign=="zero":
            return np.array(archive()[f"384_{level}_128_wave_zero_{n}"]["record"][T:T+513])
        name = f"384_{level}_{T}_{shape}_{sign}_{n}"
        if name in archive():
            return np.array(archive()[name]["record"][T:T+513])
        return np.array(rows[f"{level}_{shape}_{T}_{sign}_{n}"]["record"])
    zero = get("zero")
    odd,even = old.parity(get("plus"),get("minus"),zero)
    hodd,heven = old.parity(get("small"),get("negative"),zero)
    def sample(x):
        return {str(t):float(x[t]) for t in TIMES}
    def rate(x):
        return float((x[512]-x[256])/256)
    linear = old.linear(odd,hodd)
    return dict(odd=sample(odd),even=sample(even),half_even=sample(heven),quiet=sample(zero),
        even_error=sample(abs(even-4*heven)),slope=rate(even),half_slope=rate(heven),
        late_rms=float(np.mean(np.diff(linear[256:])**2)**.5),
        derivative=(m.K(.85)-m.K(.60))*1.e-6*J[shape]/T)


def reduce(rows,flags):
    out,series,stat = {},{},{}
    for k,row in rows.items():
        if "lost" not in row and row["charge"]>1.e-9:
            flags.append(k+" charge")
    for level in ("inferred","passive"):
        first,last = static(level,.01),static(level,.005)
        alpha = (4*last-first)/3
        stat[level] = dict(first=first,last=last,alpha=alpha)
        for shape in J:
            table = {}
            for T in DURATIONS:
                label = f"{level}_{shape}_{T}"
                try:
                    sets = {str(n):experiment(rows,T,shape,level,n) for n in c.MESH}
                except KeyError as e:
                    flags.append(label+" missing "+str(e))
                    continue
                out[label] = sets
                v,prev = sets["96"],sets["48"]
                even = v["even"]
                stats = dict(cut=even["0"],end=even["512"],slope=v["slope"],rms=v["late_rms"],
                    half_change=v["even_error"]["0"],derivative=v["derivative"],
                    static=alpha*1.e-6*T*F2[shape],
                    cut_change=abs(even["0"]-prev["even"]["0"]),
                    end_change=abs(even["512"]-prev["even"]["512"]),
                    slope_change=abs(v["slope"]-prev["slope"]),
                    cut_ratio=even["0"]/v["derivative"],end_ratio=even["512"]/v["derivative"])
                if T//2 in DURATIONS and str(T//2) in table:
                    earlier = table[str(T//2)]
                    for name in ("cut","end"):
                        if earlier[name]:
                            stats[name+"_doubling"] = stats[name]/earlier[name]
                table[str(T)] = stats
            series[level+"_"+shape] = table
    for row in rows.values():
        if "record" in row:
            row["every16"] = row.pop("record")[::16]
    return dict(series=series,checks=out,stationary=stat)


if __name__=="__main__":
    scheduled.study("duration","pulse_duration",{**q.SOURCES,"pulses":sha(OLD),
        **{k:sha(scheduled.AREA/k) for k in ("moment_forecast.md","moment_response.py",
            "closed_pulse.py","derivative_forecast.md")}},trial,reduce)
