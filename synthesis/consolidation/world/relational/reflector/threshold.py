"""Frozen high switch and the original local reader on two intermediate couplings."""
from . import flux, counter
from .batch import HERE, run

FILES = [HERE/name for name in ("threshold-protocol.md","threshold-push.json","circulation.py",
         "counter.py","flux.py","mirror-counter.json","mirror-flux.json","mirror-returns.json")]
TRIALS = {f"{method}-{g}-{steps}":(method,g,steps)
          for method in ("counter","flux") for g in (24,48) for steps in (8*g,16*g)}


def evaluate(part):
    method,g,n = TRIALS[part]
    z = counter.observe(512,g,n) if method=="counter" else flux.trial(2,512,g,n)
    flags = []
    if max(z["energy_error"],z["momentum_error"],z.get("max_local",0.))>=1.e-5:
        flags.append("physical balance")
    if method=="counter":
        z.update(high_switch=z["peak"]>=3.e-5,scaled_peak=g*z["peak"],
                 sensitive_ticks=len(z["events"]["primary"]["ticks"]))
        if z["high_switch"]!=(g==24) or z["sensitive_ticks"]!=8:
            flags.append("counter")
        if abs(z["scaled_peak"]/.00104-1)>=.02:
            flags.append("peak")
    else:
        z.update(eighth_energy=z["left"][-1]["signed_energy"],
                 max_product=max(abs(h["product"]) for h in z["right"]+z["left"][:-1]))
    return dict(result=z,flags=flags)


def review(rows):
    flags,results = [],{}
    for g in (24,48):
        a,b = [rows[f"counter-{g}-{m*g}"]["result"] for m in (8,16)]
        c,d = [rows[f"flux-{g}-{m*g}"]["result"] for m in (8,16)]
        energy,clock = 0.,0.
        for side in ("left","right"):
            for x,y in zip(c[side],d[side],strict=True):
                energy = max(energy,max(abs(x[k]-y[k])/.01 for k in ("before","energy")))
                clock = max(clock,abs(x["clock"]-y["clock"]))
        for level in counter.LEVELS:
            for field in ("ticks","resets"):
                first,second = [z["events"][level][field] for z in (a,b)]
                if len(first)!=len(second):
                    flags.append(f"{g} counts")
                clock = max([clock]+[abs(x-y) for x,y in zip(first,second)])
        peak = abs(a["peak"]/b["peak"]-1)
        if max(clock,peak)>=1.e-4 or energy>=1.e-5:
            flags.append(f"{g} refinement")
        out = {k:b[k] for k in ("peak","scaled_peak","high_switch","sensitive_ticks")}
        out.update(eighth_energy=d["eighth_energy"],max_product=d["max_product"],
                   refinement=dict(peak=peak,energy=energy,clock=clock))
        results[str(g)] = out
    for m in (8,16):
        for key in ("eighth_energy","max_product"):
            first,second = [rows[f"flux-{g}-{m*g}"]["result"][key] for g in (24,48)]
            if abs(first)<=abs(second):
                flags.append(f"{key} trend at {m}g")
    return dict(results=results,flags=flags)


if __name__=="__main__":
    run("mirror-threshold",TRIALS,FILES,evaluate,review)
