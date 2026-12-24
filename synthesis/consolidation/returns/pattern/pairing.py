"""Can a local charge predict the mass residual without measuring the mass?"""
import sys
from pathlib import Path
import numpy as np
from rip_queue.data import sha
from rip_queue.science import evidence, verdict
from . import outgoing as o

GRID = dict(separation=["12","10","16"],phase=["16","0","8","24"],
            law=["1","0","0.5","linear"],resolution=["16","32","64"])


def archive():
    return dict(code=sha(Path(__file__)),evolution=o.archive())


def partner(z):
    return np.array([z[0].conj(),-z[1].conj()])


def mix(z,b):
    return np.hypot(1.,abs(b))*z+b*partner(z)


def charge(z,n):
    return np.sum(z[0]**2-z[1]**2)/n


def separate(q,d):
    base = np.sqrt(max(0.,q*q-abs(d)**2))
    return base,d/(q+base)


def unmix(z,r):
    return (z-r*partner(z))/np.sqrt(1.-abs(r)**2)


def realpair(x):
    return [float(x.real),float(x.imag)]


def read(x,z,n,density,law,centre,radius,held):
    mask = abs(x-centre)<=radius
    f = z[:,mask]
    q,e,p = (float(np.sum(density[k][mask])/n) for k in ("Q","E","P"))
    d = charge(f,n)
    out = dict(centre=centre,Q=q,E=e,P=p,D=realpair(d))
    if q<1.e-7 or q<=abs(d)+1.e-10 or e<=abs(p):
        return out
    base,r = separate(q,d)
    mass = float(np.sqrt(e*e-p*p))
    rate = p/e
    out.update(mass=mass,velocity=rate,ratio=realpair(r),base=float(base),
               negative_fraction=float(.5*(1.-base/q)))
    # Evaluate the one-frequency prediction first. Estimate the mixture using
    # either this window or the frozen complex ratio from the first observation.
    if held is None:
        held = r
    out["ratio_change"] = float(abs(held-r))
    for label,b in (("raw",0.),("instant",r),("held",held)):
        w = unmix(f,b)
        rho = np.sum(abs(w)**2,axis=0)
        amount = float(rho.sum()/n)
        dx = x[mask]-centre
        shift = float(np.average(dx,weights=rho))
        out[label+"_Q"] = amount
        out[label+"_rms"] = float(np.sqrt(np.average((dx-shift)**2,weights=rho)))
        if law=="linear" or amount>5.99:
            continue
        eps = float(law)
        angle = o.g.angle(amount,eps)
        ref = o.g.rest(angle,eps)
        out[label+"_mass_error"] = mass-ref["E"]
        out[label+"_frequency"] = ref["frequency"]
        target = o.g.wave(dx-shift,angle,rate/np.sqrt(1.-rate**2),eps)
        out[label+"_overlap"] = o.g.m.overlap(target,w)
    return out


def run(separation,phase,law,resolution,times=(400,800,1200,1600)):
    sep,n = int(separation),int(resolution)
    x = o.g.m.grid(n,times[-1]+sep+28)
    z = o.start(x,n,sep,int(phase))
    def totals(r):
        return {k:float(np.sum(r[k])/n) for k in ("Q","E","P")}
    initial = totals(o.fields(z,n,law))
    now,held,samples = 0,{},[]
    for t in times:
        o.advance(z,n,law,(t-now)*n,(now+sep+4)*n+1)
        now = t
        density = o.fields(z,n,law)
        peaks = o.peaks(x,z,n)
        row = dict(t=t,total=totals(density),global_D=realpair(charge(z,n)),
                   symmetry=float(np.max(abs(z[0]-z[1,::-1]))))
        for sign,side in ((1,"right"),(-1,"left")):
            peak = next((p for p in peaks if sign*p[0]>12.),None)
            row[side] = {}
            if peak is None:
                continue
            for radius in (12,20,32):
                key = (side,radius)
                item = read(x,z,n,density,law,peak[0],radius,held.get(key))
                item["isolated_from_origin"] = abs(peak[0])>radius
                if t==times[0] and "ratio" in item:
                    held[key] = complex(*item["ratio"])
                if key not in held:
                    item = {k:v for k,v in item.items() if not k.startswith("held_")}
                row[side][str(radius)] = item
        samples.append(row)
    return dict(inputs=archive(),parameters=dict(separation=separation,phase=phase,law=law,
                resolution=resolution),initial=initial,samples=samples)


if __name__=="__main__":
    evidence("reading",run(*sys.argv[1:]))
    verdict("diagnostic")
