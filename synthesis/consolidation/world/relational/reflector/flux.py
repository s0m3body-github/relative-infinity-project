"""Refined clocks with a separate lab-energy integral and local light-cone balances."""
import json
from math import cosh, exp, log1p
import numpy as np

from .batch import HERE, run, tests
from .circulation import solve

BASE = HERE/"mirror-returns.json"
FILES = [BASE,HERE/"test_flux.py",HERE/"circulation.py",HERE/"flux-push.json",
         HERE/"flux-protocol.md",HERE/"return-protocol.md"]
TRIALS = {f"e{j}-{length}-g{g:g}":(j,length,g)
          for j in (2,4) for length in (128,512) for g in
          ((16,) if j==4 else ((16,32,64) if length==512 else (.25,1,16,32,64)))}
SIDES = ("right","left")


def trial(j,length,g,steps):
    k = 10.**-j
    prior = json.loads(BASE.read_bytes())["results"][f"e{j}-{length}-wide"]["fine"]
    # Read only the frozen ideal contacts and window definitions.
    ends = np.array([[x["window_end"]*length for x in prior[side]] for side in SIDES])
    readings,tail = solve(k,float(length),float(g),1./steps,ends)
    de,dp,margin,escape,remaining,eta_r,eta_l,u_r,u_l = map(float,tail)
    local = 0.
    z = dict(k=k,L=length,g=g,steps=steps,energy_error=de,momentum_error=dp,
             balance=max(de,dp),margin=margin,escaped=escape,remaining=remaining,
             final_eta=[eta_r,eta_l],final_u=[u_r,u_l])
    for side,values in zip(SIDES,readings,strict=True):
        z[side] = []
        p0,b0,h0,ret0,loss0 = 1.,1.,1.,0.,0.
        for ref,row in zip(prior[side],values,strict=True):
            energy,moment,ret,loss,lab,eta,u = map(float,row)
            h = exp(eta)
            p,b = h*(1+u),(1+u)/h
            r,w = ret-ret0,loss-loss0
            d1,d2 = p-p0-2*(lab-w), b-b0+2*r
            inferred = .5*(b0-(1+u)**2/(p0+2*(lab-w)))
            local = max(local,abs(d1)/k,abs(d2)/k,abs(r-inferred)/k)
            clock = moment/(energy*length) if energy>=k*1.e-8 else None
            reading = dict(energy=energy,before=lab/h0,lab=lab,clock=clock,
                           rapidity=eta,internal=u,stored_lab=(1+u)*cosh(eta)-1,
                           loss=w,r_from_balance=inferred,error_plus=d1,error_minus=d2,
                           ideal_clock=ref["ideal_clock"],ideal_energy=ref["ideal_energy"],
                           signed_energy=energy/ref["ideal_energy"]-1,
                           signed_before=lab/h0/ref["ideal_energy"]-1,
                           perfect_integral=.5*log1p(2*lab/h0))
            reading["return"] = r
            z[side].append(reading)
            p0,b0,h0,ret0,loss0 = p,b,h,ret,loss
    z["max_local"] = local
    previous,reference = 0.,0.
    for i,(r,l) in enumerate(zip(z["right"],z["left"],strict=True)):
        if None not in (l["clock"],previous):
            dt = l["clock"]-previous
            l.update(interval=dt,ideal_interval=l["ideal_clock"]-reference,
                     signed_interval=dt/(l["ideal_clock"]-reference)-1)
            if r["clock"] is not None:
                r.update(product=r["energy"]*dt/(2*k)-1,before_product=r["before"]*dt/(2*k)-1)
        previous,reference = l["clock"],l["ideal_clock"]
        if i<7 and None not in (l["clock"],r["clock"],z["right"][i+1]["clock"]):
            dt = z["right"][i+1]["clock"]-r["clock"]
            l.update(product=l["energy"]*dt/(2*k)-1,before_product=l["before"]*dt/(2*k)-1)
    return z


def evaluate(part):
    if part=="tests":
        return tests(__package__+".test_flux",__package__+".test_return.Cavity.test_no_interaction")
    j,L,g = TRIALS[part]
    steps = max(128,int(8*g))
    a,b = [trial(j,L,g,n) for n in (steps,steps*2)]
    pairs = [(old,new) for side in SIDES for old,new in zip(a[side],b[side],strict=True)]
    diff_e = max(abs(x[key]-y[key])/b["k"] for x,y in pairs for key in ("energy","before"))
    diff_t = max(abs(x["clock"]-y["clock"]) for x,y in pairs if None not in (x["clock"],y["clock"]))
    flags = []
    if any((x["clock"] is None)!=(y["clock"] is None) for x,y in pairs):
        flags.append("missing on one mesh")
    if diff_t>=1.e-4 or diff_e>=1.e-5:
        flags.append("refinement")
    for result in (a,b):
        if not (max(result["balance"],result["max_local"])<1.e-5 and result["margin"]>0.):
            flags.append("conservation or causality")
    return dict(coarse=a,fine=b,clock_refinement=diff_t,energy_refinement=diff_e,flags=flags)


def review(rows):
    results = {}
    failed = []
    for key in TRIALS:
        z = rows[key]["fine"]
        left,right = z["left"],z["right"]
        products = [h for h in right+left if "product" in h]
        intervals = [h["signed_interval"] for h in left if "signed_interval" in h]
        results[key] = dict(returns=sum(h["clock"] is not None for h in left),
            count=len(products),max_interval=max(map(abs,intervals)),last=left[-1].get("signed_interval"),
            max_product=max(abs(h["product"]) for h in products),
            max_before=max(abs(h["before_product"]) for h in products),
            eighth_energy=left[-1]["signed_energy"],escape=z["escaped"])
        if z["k"]==.01 and z["g"]>=16:
            if abs(right[0]["signed_before"])>=1.e-6 or not -.011<right[0]["signed_energy"]<-.008:
                failed.append(key+" first-frame comparison")
    for key in ("e2-512-g64","e2-512-g16","e4-512-g16"):
        result = results[key]
        if result["returns"]!=8 or result["count"]!=15 or result["max_interval"]>=.02:
            failed.append(key+" clock")
        if result["max_product"]>=.1:
            failed.append(key+" product")
    for j in (2,4):
        if abs(results[f"e{j}-512-g16"]["last"])>=abs(results[f"e{j}-128-g16"]["last"]):
            failed.append(f"e{j} g16 length trend")
    for k in ("max_product","eighth_energy"):
        a,b,c = (abs(results[f"e2-512-g{g}"][k]) for g in (16,32,64))
        if not a>b>c:
            failed.append(k+" coupling trend")
    maxima = {k:max(rows[p][k] for p in TRIALS) for k in ("clock_refinement","energy_refinement")}
    for k in ("energy_error","momentum_error","max_local"):
        maxima[k] = max(rows[p][mesh][k] for p in TRIALS for mesh in ("coarse","fine"))
    return dict(results=results,maxima=maxima,failed_predictions=failed,flags=failed)


if __name__=="__main__":
    run("mirror-flux",(*TRIALS,"tests"),FILES,evaluate,review)
