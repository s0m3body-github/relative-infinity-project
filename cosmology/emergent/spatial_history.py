"""Stationary equilibria in the full stretched log field and aligned phase windows."""
from . import scheduled,carrier as c,slow_history as h,moment_response as m,cancellation as p
from scipy.interpolate import CubicSpline
from scipy.integrate import cumulative_trapezoid
from rip_queue.data import sha
import numpy as np
import json

EXPECTED = {1:-193.50,2:-48.38,4:-12.09,8:-3.02,16:-.756,32:-.189}
OLD = scheduled.AREA/"speed_review_results.json"


def baseline(n):
    return json.loads(OLD.read_bytes())["rows"][f"frozen_full_{n}_96"]["clock"]["64"]


def offset(src,x,ell):
    # Symmetrize the tiny seam truncation error and enforce an even slope at the join.
    z = np.log1p(src.phi)
    mid = len(z)//2
    field = .5*(np.r_[z[mid:],z[0]]+z[mid::-1])
    profile = CubicSpline(np.arange(mid+1)/src.n,field,bc_type="clamped")
    return np.expm1(profile(np.clip(x/ell,0.,24.)))


def phase(rates,t):
    return cumulative_trapezoid(rates,t,axis=1,initial=0.)


def edges(phi,t,factor=1):
    ticks = phi[0]*factor/(2*np.pi)
    if np.min(np.diff(ticks))<=0:
        raise ArithmeticError("nonmonotone clock")
    return np.interp(np.arange(int(ticks[-1])+1),ticks,t)


def ratios(phi,t,send):
    a,b = [np.diff(np.interp(send,t,row)) for row in phi]
    r = b/a
    return (1.e6*(r/r[0]-1.)).tolist()


def peak(x):
    j = int(np.argmax(np.abs(x)))
    return x[j],j


def measure(phi,t,reference):
    series = ratios(phi,t,edges(phi,t,64))
    ppm,cycle = peak(series)
    mapped = ratios(phi,t,reference)
    return dict(ppm=ppm,cycle=cycle,mapped=mapped,clock14=mapped[14])


def history_error(a,b):
    err = np.array(a)-np.array(b)
    value,index = peak(err)
    return dict(signed=float(value),index=index,rms=float(np.sqrt(np.mean(err*err))))


def trial(key):
    ell,n,order = map(int,key.split("_"))
    src = c.initial(n,"base","low",0.,.5)
    g = p.Grid(48*ell,order)
    t = np.arange(961)/4
    signal,rates,local,seed = [],[],[],None
    seam,error = 0.,0.
    mid = len(src.x)//2
    delta = m.K(.85)-m.K(.6)
    for i in range(len(t)):
        if i:
            c.advance(src,n//4)
        signal.append(src.z[:,:,mid].sum(axis=1))
        field = offset(src,g.x,ell)
        sol = g.solve(p.BASE,0.,offset=field,seed=seed)
        seed = sol.y
        rates.append(sol.w)
        seam,error = max(seam,sol.edge),max(error,sol.error)
        z = np.log1p(src.phi[mid-1:mid+2])
        xx = (z[0]+z[2]-2*z[1])*n*n/ell**2
        mass = 1+field[0]
        local.append(np.cos(p.BASE)*mass*(1+np.array([0.,delta*xx/mass**2])))
    rates = np.stack(rates).T
    origin = edges(h.q.phase_trace(signal),t)
    a = measure(phase(rates,t),t,origin)
    b = measure(phase(rates[:,::2],t[::2]),t[::2],origin)
    l = measure(phase(np.stack(local).T,t),t,origin)
    return dict(**a,coarse=b["ppm"],sample=abs(a["ppm"]-b["ppm"]),
        target=EXPECTED[ell],error=a["ppm"]-EXPECTED[ell],omega=rates.tolist(),
        local=l,local_gap=history_error(a["mapped"],l["mapped"]),
        seam=float(seam),residual=float(error))


def reduce(rows,flags):
    out,series = {},{}
    t = np.arange(961)/4
    for n in (24,48,96):
        ref = rows[f"1_{n}_144"]
        if "lost" in ref:
            continue
        fixed = edges(phase(ref["omega"],t),t,64)
        reference = ratios(phase(ref["omega"],t),t,fixed)
        for ell in EXPECTED:
            key = f"{ell}_{n}_144"
            a,b = rows[key],rows[f"{ell}_{n}_96"]
            if "lost" in a or "lost" in b:
                continue
            mapped = ratios(phase(a["omega"],t),t,fixed)
            series[key] = mapped
            item = {k:a[k] for k in ("ppm","cycle","target","error","clock14","sample","residual","seam")}
            item.update(order=abs(a["ppm"]-b["ppm"]),cycle38=mapped[38],
                original_history=history_error(a["mapped"],np.asarray(ref["mapped"])/ell**2),
                slow_history=history_error(mapped,np.asarray(reference)/ell**2),
                local_peak=a["local"]["ppm"],local_cycle=a["local"]["cycle"],
                local_mapped_gap=a["local_gap"])
            if ell==1:
                item["old_peak_change"] = abs(a["ppm"]-baseline(n)["ppm"])
            if n==96 and f"{ell}_96_192" in rows and "lost" not in rows[f"{ell}_96_192"]:
                item["higher_order"] = abs(a["ppm"]-rows[f"{ell}_96_192"]["ppm"])
            if a["seam"]>1.e-4 or a["residual"]>1.e-10:
                flags.append(key+" boundary")
            out.setdefault(str(ell),{})[str(n)] = item
    for k,data in out.items():
        if "96" in data and "48" in data:
            data["mesh"] = {name:abs(data["96"][name]-data["48"][name])
                            for name in ("ppm","clock14","cycle38")}
    return dict(summary=out,aligned_ppm=series)


if __name__=="__main__":
    scheduled.study("spatial","spatial_history",{**h.q.SOURCES,"old_frozen":sha(OLD),
        **{k:sha(scheduled.AREA/k) for k in ("moment_forecast.md","moment_response.py","slow_history.py")}},trial,reduce)
