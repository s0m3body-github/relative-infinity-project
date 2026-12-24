"""Independent stationary predictions and cross-checks of the finished records."""
import json
from functools import lru_cache
import numpy as np
from scipy.integrate import cumulative_trapezoid
from rip_queue.data import sha
from . import scheduled,carrier as c,dressed as d,cancellation as p,scalar_speed as speed
from . import clock_paths as q,slow_history as h

NAMES = ("slow_history","speed_review","scalar_speed","closed_pulse",
         "signal_comparison","signal_left")


@lru_cache(maxsize=None)
def record(name):
    return json.loads((scheduled.AREA/(name+"_results.json")).read_bytes())


def sigma(x,a,m):
    r = np.cosh(2*m*np.sin(a)*x)
    u = np.cos(a)
    return 4*m*np.sin(a)**2*(1+u*r)/(r+u)**2


def response(x,a,m):
    return np.imag(sigma(x,a+1.e-20j,m))/(4.e-20)


def clock_rates(x,f,n):
    j = len(x)//2
    m = 1+f[j]
    hxx = n*n*(f[j-1]+f[j+1]-2*f[j])
    base = m*np.cos(p.BASE)
    coeff = np.stack([response(x,a,m) for a in p.BASE])/n
    return base+coeff@(f-f[j]),base+coeff@(.5*hxx*x*x)


def spatial(n):
    src = c.initial(n,"base","low",0.,.5)
    times = np.arange(961)/4
    rates,signal = [],[]
    for i in range(len(times)):
        if i:
            c.advance(src,n//4)
        signal.append(src.z[:,:,len(src.x)//2].sum(axis=1))
        rates.append(clock_rates(src.x,src.phi,n))
    ref = q.phase_trace(signal)
    old = record("speed_review")["rows"][f"frozen_full_{n}_96"]
    target = np.array(old["profile_ppm"])
    out = {}
    for key,rate in zip(("whole","quadratic"),np.swapaxes(np.array(rates),0,1)):
        ratio = rate[:,1]/rate[:,0]
        profile = (ratio/ratio[0]-1)*1.e6
        phases = cumulative_trapezoid(rate.T,times,axis=1,initial=0.)
        points = np.interp([0.,1.,14.,15.],ref[0]/(2*np.pi),times)
        a,b = [np.diff(np.interp(points,times,row)) for row in phases]
        cycle14 = 1.e6*((b[2]/a[2])/(b[0]/a[0])-1)
        peaks = {}
        for s in h.PPM:
            ticks = phases[0]*s/(2*np.pi)
            intervals = np.diff(np.interp(np.arange(int(ticks[-1])+1),ticks,phases[1]))
            drift = intervals/intervals[0]-1.
            cycle = int(np.argmax(abs(drift)))
            dynamic = record("slow_history")["rows"][f"full_{s}_{n}"]
            frozen = old["clock"][str(s)]
            peaks[str(s)] = dict(cycle=cycle,prediction=float(1.e6*drift[cycle]),
                frozen=frozen["ppm"],dynamic=dynamic["ppm"],frozen_cycle=frozen["cycle"],
                dynamic_cycle=dynamic["cycle"],predicted14=cycle14,frozen14=frozen["clock14"],
                dynamic14=1.e6*dynamic["matched"]["clock14"])
        out[key] = dict(profile_max_error=float(np.max(abs(profile-target))),
                        rms_error=float(np.sqrt(np.mean((profile-target)**2))),peaks=peaks)
    return out


def moments(n):
    w,_ = speed.constants(speed.SPEEDS["root"],speed.m.INFERRED)
    moments = []
    for a in p.BASE:
        state,_,_ = d.prepare((a,),0.,speed.m.INFERRED,384,n,tol=1.e-10)
        z = state.z[0]
        fields = c.motion.fields(z,1/n,0.,1+state.phi,1.)
        grad = c.motion.derivative(state.phi,1/n)
        energy = (fields["E"].sum()+.5*((c.SPEED*grad)**2+
                  (c.OMEGA*state.phi)**2).sum()/state.kappa)/n
        moment = (state.x**2)@fields["weight"]/n
        moments.append(dict(E=float(energy),I2=float(moment),term=float(w*w*moment/energy)))
    return moments


def trial(key):
    return dict(spatial=spatial(int(key)),moments=moments(int(key)))


def phase_change(x):
    return dict(end=float(x[-1]),mean_rate=float((x[-1]-x[0])/2048),
        last_rate=float((x[-1]-x[1024])/1024),
        quarters=[float((x[i+512]-x[i])/512) for i in range(0,2048,512)])


def recovery():
    out = {}
    for k,data in record("closed_pulse")["windows"].items():
        v = data["96"]
        mid = data["48"]
        even = v["even"]["2048"]
        window = v["linear"]["2048"]
        out[k] = dict(even=even["end"],late_slope=even["slope"],
            mesh=abs(even["end"]-mid["even"]["2048"]["end"]),
            half=even["end"]/v["small_even"]["2048"]["end"],
            max_quadratic_residual=v["even_difference"],
            crossings=window["crossings"],linear_late_mean=window["late_mean"],
            linear_mean_change=abs(window["late_mean"]-mid["linear"]["2048"]["late_mean"]),
            linear_span=window["phase_span"],linear_rms=window["rate_rms"])
        def history(sign):
            label = k if sign!="zero" else k.replace("hump","wave")
            return np.array(record("closed_pulse")["rows"][label+"_"+sign+"_96"]["record"])[-2049:]
        trace = .5*(history("plus")+history("minus"))-history("zero")
        out[k]["time"] = phase_change(trace)
    return out


def signals():
    results = record("signal_comparison")
    rows = results["rows"]
    out = {}
    for k,values in results["comparisons"].items():
        if "inferred" not in k:
            continue
        def at(level,n,g):
            return rows[k.replace("inferred",level)+"_right_"+str(n)]["gates"][g]
        group = {}
        for gate,v in values.items():
            f = at("passive",96,gate)
            def excess(n):
                return at("inferred",n,gate)["cycles"]-at("passive",n,gate)["cycles"]
            group[gate] = dict(**v,passive=f["cycles"],change=abs(excess(96)-excess(48)),
                previous=abs(excess(48)-excess(24)),equal=at("equal",96,gate)["cycles"])
        out[k] = group
    return dict(trajectories=len(rows),repaired=len(record("signal_left")["rows"]),
        equal_max=max(results["equal_checks"].values()),gates=out)


def reduce(rows,flags):
    for name in NAMES:
        if record(name)["flags"]:
            flags.append(name)
    if any("lost" in v for v in rows.values()):
        return {}
    review = record("speed_review")
    moment = {k:v["moments"][0]["term"]-v["moments"][1]["term"] for k,v in rows.items()}
    predictions = {}
    expected = review["rows"]["small_0.60_inferred_384"]["ratio"]-review["rows"]["small_0.85_inferred_384"]["ratio"]
    for t,v in review["force"].items():
        obs = v["estimates"]
        difference = obs["full"]["fourth"]-obs["internal"]["fourth"]
        predictions[t] = dict(full=obs["full"]["fourth"],internal=obs["internal"]["fourth"],
            measured=difference,prediction=moment["96"],residual=difference-moment["96"],
            impulse=obs["impulse"]["fourth"],predicted_impulse=expected,
            impulse_residual=obs["impulse"]["fourth"]-expected)
    scans = {}
    for order in ("112","160"):
        series = [r for k,r in review["search"].items() if k.endswith("_"+order)]
        scans[order] = dict(roots=sum(r["count"] for r in series),
            candidates=sum(len(r["candidates"]) for r in series),
            nearest=min([r["nearest"] for r in series if r["nearest"]],key=lambda v:abs(v["curvature"])))
    return dict(moment=moment,centres=predictions,signals=signals(),pulse=recovery(),search=scans)


if __name__=="__main__":
    sources = {**speed.old.SOURCES,**q.SOURCES,
        **{k:sha(scheduled.AREA/k) for k in ("scalar_speed.py","slow_history.py")},
        **{k:sha(scheduled.AREA/(k+"_results.json")) for k in NAMES}}
    scheduled.study("records","record_audit",sources,trial,reduce)
