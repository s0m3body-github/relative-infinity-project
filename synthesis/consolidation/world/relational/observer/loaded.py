"""One prescribed incident field, reciprocal motion and two independent record paths."""
import json
from math import atan, cos, cosh, exp, hypot, log, pi, sin, sinh, sqrt, tanh
from pathlib import Path
import numpy as np

from simulator.physical_memory import OMEGA, njit, step, totals
from ..reflector.batch import run, tests
from .passive import DELAYS, D, ETA, K

HERE = Path(__file__).parent
FILES = [HERE/name for name in ("protocol.md","passive.py","observer-passive.json",
                                 "correction-push.json","../reflector/mechanics.md")]
FILES += ["simulator/"+f+".py" for f in ("physical_memory","test_physical_memory","reflector")]
MODES = {"probe":(0.,0.),"spring":(.01,0.),"energy":(0.,1.),"both":(.01,1.),"light":(.001,0.)}
STANDARD = ("one",*(str(d) for d in DELAYS),"empty")
ADVERSE = ("late","missing","extra","weak","strong","lateempty")
CASES = {f"{g}-{mode}-{name}":(g,mode,name) for g in (16,64,256) for mode in MODES
         for name in (("one","192","384") if mode=="light" else STANDARD+(ADVERSE if g==64 else ()))}


def prepare(name):
    """Triples of design time, nominal acceleration multiplier and field gain."""
    if name=="one":
        return [(0.,2.,1.)]
    if name=="empty":
        return []
    if name in ADVERSE:
        wait = float(np.random.default_rng(625217).uniform(0,16))
        if name=="lateempty":
            return []
        gain = {"weak":(.99,1.01),"strong":(1.01,.99)}.get(name,(1.,1.))
        return [(wait,1.,gain[0]),(wait+192,1.,0. if name=="missing" else gain[1])]+(
                [(wait+384,1.,1.)] if name=="extra" else [])
    return [(0.,1.,1.),(float(name),1.,1.)]


@njit
def incident(t,lobes):
    angle,value = 0.,0.
    for i in range(len(lobes)):
        start,n,gain = lobes[i]
        u = (t-start)/D
        if u>=1.:
            angle += ETA*n/2
        elif u>0.:
            angle += ETA*n/2*(u-2*sin(2*pi*u)/(3*pi)+sin(4*pi*u)/(12*pi))
            value += gain*sqrt(2*ETA*n/(3*D))*sin(pi*u)**2
    h0 = exp(angle)
    return value*h0*complex(cos(t),-sin(t)),h0


@njit
def propagate(lobes,g,m,beta,n):
    lam = sqrt(2*g)
    y = (0j,0j,0.,0.,0.,0.,0.,0.,0.,0.,0.)
    de,dp,peak = 0.,0.,0.
    first = y
    length = lobes[-1,0]+D if len(lobes) else 0.
    steps = int(length*n)+1
    old = incident(0.,lobes)
    blank = (0j,0.)
    for j in range(steps):
        mid = incident((j+.5)/n,lobes)
        end = incident((j+1.)/n,lobes)
        y = step(y,1./n,old,mid,end,lam,m,beta)
        old = end
        a = totals(y,m,beta)
        de,dp,peak = max(de,abs(a[0])),max(dp,abs(a[1])),max(peak,a[5])
    # With no light left in the incoming wave, integrate in actual proper time.
    for cut in (768.,1152.):
        if y[7]>=cut:
            raise ArithmeticError("drive overlaps readout")
        while y[7]<cut:
            previous = y[7]
            h = min(1./n,cut-previous)
            y = step(y,h,blank,blank,blank,lam,m,beta)
            if not previous<y[7]<=cut:
                raise ArithmeticError("proper-time update failed")
            a = totals(y,m,beta)
            de,dp,peak = max(de,abs(a[0])),max(dp,abs(a[1])),max(peak,a[5])
        if cut==768.:
            first = y
    return first,y,de,dp,peak


def read(y,m,beta):
    de,dp,delta,p,stored,u,e,strain = totals(y,m,beta)
    q,v,eta,x,xi,z,dz,tau,k,r,w = y
    rel = xi-eta
    per_mass = 2*sinh(rel/2)**2+.5*(OMEGA*x)**2
    ideal = k/(1+2*k)
    identity = (2*(k-w)-delta*(2+delta))/(2*(1+2*(k-w)))
    loss = 1-r/ideal if k else None
    floor = delta/k*(1+delta/2) if k else None
    return dict(time=tau,face_eta=eta,bead_eta=xi,cm_speed=p/(1+stored),
                mechanical=[tanh(rel),OMEGA*x],mechanical_per_mass=per_mass,
                mechanical_energy=m*per_mass,excitation=[dz,OMEGA*z],excitation_energy=e,
                field_oscillator=u,face_energy=stored-m*(cosh(xi)-1),
                total_lab_excess=stored,delta=delta,incident=k,returned=r,transmitted=w,
                identity_error=(r-identity)/(k or K),loss=loss,loss_floor=floor,
                slack=None if not k else loss-floor)


def solve(g,m,beta,lobes,n):
    a,b,de,dp,peak = propagate(np.array(lobes,dtype=float).reshape(-1,3),float(g),m,beta,n)
    first,final = read(a,m,beta),read(b,m,beta)
    scale = final["incident"] or K
    return dict(samples_per_unit=n,first=first,final=final,peak=peak,
                energy_error=de/scale,momentum_error=dp/scale)


def distance(x,y):
    return hypot(x[0]-y[0],x[1]-y[1])


def evaluate(part):
    if part=="tests":
        return tests("simulator.test_physical_memory","simulator.test_reflector",__package__+".test_passive")
    g,mode,case = CASES[part]
    m,beta = MODES[mode]
    lobes = prepare(case)
    coarse,fine = [solve(g,m,beta,lobes,n*g) for n in (8,16)]
    errors = {k:max(coarse[k],fine[k]) for k in ("energy_error","momentum_error")}
    errors["return_identity"] = max(abs(z[cut]["identity_error"]) for z in (coarse,fine)
                                     for cut in ("first","final"))
    errors["shortfall"] = max(0.,max(-(z[cut]["slack"] or 0.) for z in (coarse,fine)
                                     for cut in ("first","final")))
    errors["lab_change"] = max(abs(coarse[cut][key]-fine[cut][key])/K for cut in ("first","final")
                    for key in ("incident","returned","transmitted","delta","total_lab_excess"))
    errors["mode_change"] = max(distance(coarse[cut][key],fine[cut][key])/ETA for cut in ("first","final")
                    for key in ("mechanical","excitation"))
    flags = [k for k,x in errors.items() if not x < (1.e-4 if k=="mode_change" else 1.e-5)]
    if not lobes and fine["final"]["total_lab_excess"]!=0.:
        flags.append("empty")
    if case in STANDARD and lobes and abs(fine["final"]["incident"]/K-1)>1.e-6:
        flags.append("preparation")
    return dict(g=g,m=m,beta=beta,field=lobes,coarse=coarse,fine=fine,errors=errors,flags=flags)


def review(rows):
    flags,table,changes = [],{},{}
    ideal = json.loads((HERE/"observer-passive.json").read_bytes())["results"]["d192"]["rows"][1]["energy_a"]
    for g in (16,64,256):
        for mode in MODES:
            prefix = f"{g}-{mode}"
            def readout(name):
                return rows[prefix+"-"+str(name)]["fine"]["final"]
            base = readout("one")
            ratios,states = {},{}
            for d in (192,384) if mode=="light" else DELAYS:
                data = readout(d)
                ratio = data["mechanical_per_mass"]/base["mechanical_per_mass"]
                ratios[str(d)] = ratio
                states[str(d)] = dict(spring=distance(data["mechanical"],base["mechanical"]),
                       excitation=distance(data["excitation"],base["excitation"]),
                       cm_speed=data["cm_speed"]-base["cm_speed"])
                if g==256 and mode=="probe" and abs(ratio-cos(OMEGA*d/2)**2)>=.02:
                    flags.append([prefix,d,"ideal ratio"])
            table[prefix] = dict(ratios=ratios,state_distances=states,
                  mechanical=sqrt(2*base["mechanical_per_mass"]),excitation=sqrt(2*base["excitation_energy"]),
                  relative_amplitude=sqrt(base["mechanical_per_mass"]/ideal)-1)
    for part,(g,mode,name) in CASES.items():
        z = rows[part]["fine"]
        ref = rows[f"{g}-probe-{name}"]["fine"]
        changes[part] = dict(response={k:z["final"][k]-ref["final"][k] for k in
            ("returned","transmitted","cm_speed","delta")},persistence={
            k:distance(z["first"][k],z["final"][k]) for k in ("mechanical","excitation")})
    if abs(table["256-spring"]["relative_amplitude"])>=.1:
        flags.append("mechanical amplitude")
    x = [table[f"{g}-energy"]["excitation"] for g in (16,64,256)]
    if not x[0]>x[1]>x[2]:
        flags.append("excitation ordering")
    maxima = {k:max(rows[p]["errors"][k] for p in CASES) for k in rows["16-both-one"]["errors"]}
    return dict(comparisons=table,changes=changes,maxima=maxima,flags=flags)


if __name__=="__main__":
    run("observer-loaded",(*CASES,"tests"),FILES,evaluate,review)
